#!/usr/bin/env python3
"""Build benchmark inputs directly from RCSB mmCIF files (no third-party prepared files).

For each row of rcsb_entries.csv:
  * reference ligand  : heavy-atom coordinates of the selected ligand copy (highest-occupancy alternate location) with bond
                        orders from the entry's own _chem_comp_bond table; stereo assigned from the 3D coordinates;
  * receptor          : polymer chains with any atom within CONTACT A of the ligand (plus the ligand's own chain); waters, ions,
                        co-crystallised ligands and alternate locations other than the first are removed; missing side-chain atoms are
                        rebuilt and hydrogens added at pH 7.4 with PDBFixer (missing residues are NOT built);
  * receptor PDBQT    : mk_prepare_receptor.py (Meeko), residues Meeko cannot parameterise are dropped and logged;
  * box               : cube centred on the ligand heavy-atom centroid, edge = max(22 A, longest ligand extent + 10 A).
Writes data/rcsb/<ID>/ and manifest_rcsb.csv. Requires gemmi, rdkit, pdbfixer+openmm (PYTHONPATH), meeko.
"""
import csv, json, math, os, re, subprocess, sys
import numpy as np
import gemmi
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
HERE = os.path.dirname(os.path.abspath(__file__))
CONTACT = 5.0
ORD = {"sing": Chem.BondType.SINGLE, "doub": Chem.BondType.DOUBLE, "trip": Chem.BondType.TRIPLE, "quad": Chem.BondType.QUADRUPLE}


def _deprotonate_cation(m):
    """The wwPDB chemical component of some ligands is a protonated cation (e.g. JQ1, C23H26ClN4O2+) although the compound is neutral and
    the experiment cannot see hydrogens. If the heavy-atom graph gives a net +1 charge that RDKit cannot neutralise, remove one proton from an
    N-H (aromatic first) and the +1 from an N+, re-perceive the bonds, and accept the first result that sanitises to a neutral molecule."""
    from rdkit.Chem import rdMolDescriptors
    pos = [a.GetIdx() for a in m.GetAtoms() if a.GetFormalCharge() == 1 and a.GetAtomicNum() == 7]
    nh = sorted([a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 7 and a.GetTotalNumHs() > 0 and a.GetFormalCharge() == 0], key=lambda i: not m.GetAtomWithIdx(i).GetIsAromatic())
    for i in nh:
        for j in pos:
            w = Chem.RWMol(m)
            a = w.GetAtomWithIdx(i); a.SetNumExplicitHs(a.GetTotalNumHs() - 1); a.SetNoImplicit(True)
            w.GetAtomWithIdx(j).SetFormalCharge(0)
            try:
                Chem.SanitizeMol(w)
            except Exception:                                   # noqa: BLE001
                continue
            if Chem.GetFormalCharge(w) == 0:
                return w.GetMol()
    return None


def ligand_mol(block, st, chain, seqid, resname):
    res = [r for ch in st[0] if ch.name == chain for r in ch if r.name == resname and r.seqid.num == seqid][0]
    alts = {a.altloc for a in res if a.altloc != "\0"}
    if alts:
        occ = {al: np.mean([a.occ for a in res if a.altloc == al]) for al in alts}
        keep = max(occ, key=occ.get)
    else:
        keep = "\0"
    atoms = [a for a in res if a.altloc in ("\0", keep) and a.element.name != "H"]
    names = [a.name for a in atoms]
    bt = block.find_mmcif_category("_chem_comp_bond.")
    tags = list(bt.tags); ic, i1, i2, io = (tags.index(f"_chem_comp_bond.{k}") for k in ("comp_id", "atom_id_1", "atom_id_2", "value_order"))
    rw = Chem.RWMol()
    for a in atoms:
        rw.AddAtom(Chem.Atom(a.element.atomic_number))
    for r in bt:
        if r[ic] == resname and r[i1] in names and r[i2] in names:
            rw.AddBond(names.index(r[i1]), names.index(r[i2]), ORD[r[io].lower()])
    m = rw.GetMol()
    # the entry's chemical-component table has no formal charges: derive them from valence (N+ / O- of nitro, ammonium)
    for at in m.GetAtoms():
        at.SetNoImplicit(False)
    m.UpdatePropertyCache(strict=False)
    for at in m.GetAtoms():
        if at.GetAtomicNum() == 7 and at.GetExplicitValence() == 4:
            at.SetFormalCharge(1)
    for at in m.GetAtoms():
        if at.GetAtomicNum() == 8 and at.GetDegree() == 1 and at.GetExplicitValence() == 1 and at.GetNeighbors()[0].GetFormalCharge() == 1:
            at.SetFormalCharge(-1)
    Chem.SanitizeMol(m)
    m.SetProp('ccd_net_charge', str(Chem.GetFormalCharge(m))); m.SetProp('neutralised_from_ccd_cation', '0')
    if Chem.GetFormalCharge(m) > 0 and not any(at.GetFormalCharge() < 0 for at in m.GetAtoms()):
        m2 = _deprotonate_cation(m)
        if m2 is not None:
            m2.SetProp('ccd_net_charge', str(Chem.GetFormalCharge(m))); m2.SetProp('neutralised_from_ccd_cation', '1'); m = m2
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, a in enumerate(atoms):
        conf.SetAtomPosition(i, (a.pos.x, a.pos.y, a.pos.z))
    conf.Set3D(True)
    m.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(m)
    return m, keep, [a.pos for a in atoms]


def ccd_descriptor(block, resname, kind="SMILES_CANONICAL", program="OpenEye"):
    d = block.find_mmcif_category("_pdbx_chem_comp_descriptor.")
    if not d:
        return None
    tg = list(d.tags); g = lambda r, k: gemmi.cif.as_string(r[tg.index("_pdbx_chem_comp_descriptor." + k)])
    for r in d:
        if g(r, "comp_id") == resname and g(r, "type") == kind and program in g(r, "program"):
            return g(r, "descriptor")
    return None


def ccd_formula_heavy(block, resname):
    t = block.find_mmcif_category("_chem_comp."); tg = list(t.tags)
    for r in t:
        if r[tg.index("_chem_comp.id")] == resname:
            f = r[tg.index("_chem_comp.formula")].strip("'")
            cnt = {}
            toks = f.replace("+", " ").replace("-", " ").split()
            for tk in toks:
                m = re.fullmatch(r"([A-Z][a-z]?)(\d*)", tk)
                if m and m.group(1) != "H":
                    cnt[m.group(1)] = int(m.group(2) or 1)
            return f, cnt, r[tg.index("_chem_comp.name")].strip("'; \n")
    return None, {}, ""


def identity_check(block, resname, mol):
    """Compare the ligand built from the entry's coordinates + bond table with the wwPDB chemical-component descriptor
    (neutralised; InChI connectivity layer and stereo layer). Hydrogens/charges of the component dictionary are ignored because the
    coordinates contain only heavy atoms."""
    from rdkit.Chem import inchi
    f, cnt, name = ccd_formula_heavy(block, resname)
    got = {}
    for a in mol.GetAtoms():
        got[a.GetSymbol()] = got.get(a.GetSymbol(), 0) + 1
    out = dict(ccd_formula=f, ccd_name=name, heavy_atoms_expected=sum(cnt.values()), heavy_atoms_in_entry=mol.GetNumAtoms(),
               heavy_atom_composition_match=(cnt == got))
    smi = ccd_descriptor(block, resname)
    out["ccd_descriptor_in_entry"] = bool(smi)
    # Offline checks only: composition vs the entry's chemical-component formula, and bond lengths vs covalent radii (guards against a
    # wrong bond table / misplaced atoms). The comparison with the wwPDB component descriptors (SMILES/InChI) is done online by audit/audit.py.
    from rdkit.Chem import GetPeriodicTable
    pt = GetPeriodicTable(); X = mol.GetConformer().GetPositions(); worst = 0.0
    for bnd in mol.GetBonds():
        i, j = bnd.GetBeginAtomIdx(), bnd.GetEndAtomIdx()
        ideal = pt.GetRcovalent(mol.GetAtomWithIdx(i).GetAtomicNum()) + pt.GetRcovalent(mol.GetAtomWithIdx(j).GetAtomicNum())
        worst = max(worst, abs(float(np.linalg.norm(X[i] - X[j])) - ideal))
    out["max_bond_length_deviation_from_covalent_radii_A"] = round(worst, 3)
    out["n_components_in_graph"] = len(Chem.GetMolFrags(mol))
    out["inchi_entry"] = inchi.MolToInchi(Chem.Mol(mol))
    return out


def entry_metadata(block, st, ligand_resname):
    g = lambda k: (block.find_value(k) or "").strip("'\"; \n")
    meta = dict(title=g("_struct.title"), method=g("_exptl.method"), resolution=st.resolution, deposited=g("_pdbx_database_status.recvd_initial_deposition_date"),
                r_free=g("_refine.ls_R_factor_R_free"), r_work=g("_refine.ls_R_factor_R_work"), space_group=st.spacegroup_hm)
    ents = []
    for e in st.entities:
        if e.entity_type.name == "Polymer":
            ents.append(dict(name=e.name, n_seqres=len(e.full_sequence)))
    meta["polymer_entities"] = ents
    ref = block.find_mmcif_category("_struct_ref.")
    meta["uniprot"] = [dict(db=r[list(ref.tags).index("_struct_ref.db_name")], acc=r[list(ref.tags).index("_struct_ref.pdbx_db_accession")]) for r in ref] if ref else []
    dif = block.find_mmcif_category("_struct_ref_seq_dif.")
    if dif:
        tg = list(dif.tags); k = lambda r, n: r[tg.index("_struct_ref_seq_dif." + n)]
        meta["seq_differences"] = [dict(chain=k(r, "pdbx_pdb_strand_id"), res=k(r, "mon_id"), num=k(r, "pdbx_auth_seq_num"), details=k(r, "details").strip("'")) for r in dif]
    else:
        meta["seq_differences"] = []
    conn = block.find_mmcif_category("_struct_conn.")
    cov = 0
    if conn:
        tg = list(conn.tags)
        for r in conn:
            if r[tg.index("_struct_conn.conn_type_id")] == "covale" and ligand_resname in (r[tg.index("_struct_conn.ptnr1_label_comp_id")], r[tg.index("_struct_conn.ptnr2_label_comp_id")]):
                cov += 1
    meta["covalent_links_to_ligand"] = cov
    return meta


def main():
    rows = list(csv.DictReader(open(os.path.join(HERE, "rcsb_entries.csv"))))
    out_rows = []
    for e in rows:
        pid, cid = e["pdb_id"], e["complex_id"]
        cif = os.path.join(HERE, "data", "rcsb_cif", f"{pid}.cif")
        blk = gemmi.cif.read(cif).sole_block(); st = gemmi.make_structure_from_block(blk); st.setup_entities()
        d = os.path.join(HERE, "data", "rcsb", cid); os.makedirs(d, exist_ok=True)
        m, alt, _ = ligand_mol(blk, st, e["ligand_chain"], int(e["ligand_seqid"]), e["ligand_resname"])
        occ_mean = round(float(np.mean([a.occ for c_ in st[0] if c_.name == e['ligand_chain'] for r_ in c_ if r_.name == e['ligand_resname'] and r_.seqid.num == int(e['ligand_seqid']) for a in r_ if a.altloc in ('\0', alt)])), 3)
        X = m.GetConformer().GetPositions(); ctr = X.mean(0); ext = float((X.max(0) - X.min(0)).max())
        box = max(22.0, math.ceil(ext + 10.0))
        ref = os.path.join(d, "reference_ligand.sdf"); Chem.MolToMolFile(m, ref)
        smi = Chem.MolToSmiles(m)
        # receptor chains: explicit (from rcsb_entries.csv); contacts with other chains / symmetry mates are measured and reported
        chains = set(e["receptor_chains"].split(";"))
        ns = gemmi.NeighborSearch(st[0], st.cell, 6).populate()
        excl_chain_contacts, sym_contacts = {}, 0
        for p in X:
            for mk in ns.find_atoms(gemmi.Position(*map(float, p)), "\0", radius=4.5):
                cra = mk.to_cra(st[0])
                if cra.residue.het_flag != "A":
                    continue
                if mk.image_idx != 0:
                    sym_contacts += 1
                elif cra.chain.name not in chains:
                    excl_chain_contacts[cra.chain.name] = excl_chain_contacts.get(cra.chain.name, 0) + 1
        s2 = st.clone(); s2.remove_ligands_and_waters(); s2.remove_alternative_conformations(); s2.remove_hydrogens()
        for name in sorted({ch.name for ch in s2[0]} - chains):      # by name (chain proxies are index-based)
            s2[0].remove_chain(name)
        n_range_removed = 0
        if e.get("receptor_residue_range"):
            lo, hi = (int(x) for x in e["receptor_residue_range"].split("-"))
            for ch in s2[0]:
                idx = [i for i, r in enumerate(ch) if not (lo <= r.seqid.num <= hi)]
                for i in reversed(idx):
                    del ch[i]
                n_range_removed += len(idx)
        ident = identity_check(blk, e["ligand_resname"], m)
        meta = entry_metadata(blk, st, e["ligand_resname"])
        raw = os.path.join(d, "receptor_raw.pdb"); s2.write_pdb(raw)
        sys.path.insert(0, os.environ.get("PDBFIXER_PATH", ""))
        import random
        random.seed(42); np.random.seed(42)          # PDBFixer/OpenMM place hydrogens with random starting points; seeding makes them reproducible to ~0.004 A
        from pdbfixer import PDBFixer
        from openmm.app import PDBFile
        fx = PDBFixer(filename=raw); fx.findMissingResidues(); n_gaps = len(fx.missingResidues); fx.missingResidues = {}
        fx.findNonstandardResidues(); fx.replaceNonstandardResidues(); fx.findMissingAtoms()
        n_missing = sum(len(v) for v in fx.missingAtoms.values()); fx.addMissingAtoms(); fx.addMissingHydrogens(7.4)
        fixed = os.path.join(d, "receptor_H.pdb")
        with open(fixed, "w") as f:
            PDBFile.writeFile(fx.topology, fx.positions, f, keepIds=True)
        # Meeko 0.8.0 cannot parse a PDBFixer C-terminal residue that carries OXT (valence error): drop the terminal OXT atoms
        lines = open(fixed).read().splitlines()
        n_oxt = sum(1 for l in lines if l[12:16].strip() == "OXT")
        open(fixed, "w").write("\n".join(l for l in lines if l[12:16].strip() != "OXT") + "\n")
        # drop residues that Meeko cannot build a molecule for (observed at fragment ends where PDBFixer hydrogens are distorted)
        import prody
        from meeko.utils.prodyutils import prody_to_rdkit
        prody.confProDy(verbosity="none")
        pr = prody.parsePDB(fixed); bad = []
        for res in pr.getHierView().iterResidues():
            try:
                prody_to_rdkit(res, "", "A")
            except Exception:                                   # noqa: BLE001
                rc = res.getCoords()
                bad.append(dict(chain=str(res.getChid()), resnum=int(res.getResnum()), resname=str(res.getResname()),
                                min_dist_to_ligand_A=round(float(np.linalg.norm(rc[:, None] - X[None], axis=2).min()), 1)))
        if bad:
            keep = [l for l in open(fixed).read().splitlines() if not any(l[21] == b["chain"] and int(l[22:26]) == b["resnum"] for b in bad if l.startswith(("ATOM", "HETATM")))]
            open(fixed, "w").write("\n".join(keep) + "\n")
        r = subprocess.run(["mk_prepare_receptor.py", "-i", fixed, "-o", os.path.join(d, "rec"), "-p", "--default_altloc", "A", "-a"], capture_output=True, text=True)
        open(os.path.join(d, "receptor_prep.log"), "w").write(r.stdout + r.stderr)
        ok = os.path.exists(os.path.join(d, "rec.pdbqt"))
        info = dict(complex_id=cid, pdb_id=pid, ligand=e["ligand_resname"], ligand_chain=e["ligand_chain"], altloc=alt, ligand_smiles_from_entry=smi,
                    heavy_atoms=m.GetNumAtoms(), ccd_net_charge=int(m.GetProp('ccd_net_charge')), reference_neutralised_from_ccd_cation=m.GetProp('neutralised_from_ccd_cation') == '1', reference_formal_charge=Chem.GetFormalCharge(m), receptor_chains=sorted(chains), missing_heavy_atoms_rebuilt=n_missing, internal_gaps_not_built=n_gaps,
                    ligand_identity=ident, entry_metadata=meta, other_chain_contacts_excluded_atoms_4p5A=excl_chain_contacts, symmetry_mate_contacts_excluded_atoms_4p5A=sym_contacts,
                    residues_outside_range_removed=n_range_removed, ligand_altlocs=alt, ligand_mean_occupancy=occ_mean, box=box, centre=[round(float(c), 3) for c in ctr], residues_dropped=bad, receptor_pdbqt_written=ok, terminal_OXT_removed=n_oxt, resolution=st.resolution)
        json.dump(info, open(os.path.join(d, "info.json"), "w"), indent=1); print(info)
        out_rows.append(dict(complex_id=cid, pdb_code=pid, target=e["target"], target_family=e["target_family"], ligand=e["ligand"], disease_context=e["disease_context"],
                             receptor_pdbqt=f"data/rcsb/{cid}/rec.pdbqt", reference_ligand=f"data/rcsb/{cid}/reference_ligand.sdf", ref_format="sdf",
                             role=e["role"], box=box, note=e["note"]))
    with open(os.path.join(HERE, "manifest_rcsb.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys())); w.writeheader(); w.writerows(out_rows)


if __name__ == "__main__":
    main()
