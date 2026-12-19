"""Chemically constrained, symmetry-aware, no-superposition heavy-atom RMSD between a docked pose and the crystal ligand.

analyse_pose() provides: element composition and duplicate-atom checks, bond-order comparison (when the pose carries its molecular
graph, i.e. Meeko poses), and a separate geometric check of tetrahedral and double-bond stereochemistry under the chosen atom mapping.

The docked pose is read from PDBQT (coordinates + element only). Heavy-atom connectivity of the
pose is inferred from interatomic distances (rdDetermineBonds), so the same procedure is used for
poses produced by Meeko, Open Babel or any other tool. The pose graph is matched to the reference
heavy-atom graph (element + adjacency only, bond orders ignored); RMSD is the minimum over all
graph automorphism-equivalent matches (no superposition, i.e. in the receptor frame).
"""
from __future__ import annotations
import re
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds

_AD2EL = {"C": "C", "A": "C", "N": "N", "NA": "N", "O": "O", "OA": "O", "S": "S", "SA": "S", "P": "P", "F": "F",
          "Cl": "Cl", "CL": "Cl", "Br": "Br", "BR": "Br", "I": "I", "B": "B", "Si": "Si", "SI": "Si"}


def parse_pdbqt_models(text: str):
    """Return list of (score, [(element, xyz), ...heavy atoms]) for each MODEL."""
    models, cur, score = [], None, None
    if "MODEL" not in text:                       # plain ligand file (no MODEL records): treat the whole file as one model
        text = "MODEL 1\n" + text + "\nENDMDL\n"
    for ln in text.splitlines():
        if ln.startswith("MODEL"):
            cur, score = [], None
        elif ln.startswith("REMARK VINA RESULT"):
            score = float(ln.split()[3])
        elif ln.startswith(("ATOM", "HETATM")) and cur is not None:
            t = ln[77:79].strip() if len(ln) >= 79 else ln.split()[-1]
            if t in ("HD", "H") or re.fullmatch(r"G\d", t):    # hydrogens; Meeko macrocycle glue pseudo-atoms (G0-G3)
                continue
            if re.fullmatch(r"CG\d", t):                       # real carbon at the cut ring bond
                t = "C"
            el = _AD2EL.get(t)
            if el is None:
                raise ValueError(f"unmapped AutoDock type {t}")
            cur.append((el, (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))))
        elif ln.startswith("ENDMDL") and cur is not None:
            models.append((score, cur)); cur = None
    if not models and cur:      # un-modelled file
        models.append((None, cur))
    return models


def skeleton(mol_heavy) -> Chem.Mol:
    """Heavy-atom graph with only element + adjacency (all single bonds, no charge/aromaticity)."""
    rw = Chem.RWMol()
    for a in mol_heavy.GetAtoms():
        rw.AddAtom(Chem.Atom(a.GetAtomicNum()))
    for b in mol_heavy.GetBonds():
        rw.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    m = rw.GetMol(); m.UpdatePropertyCache(strict=False)
    return m


def pose_graph(atoms):
    rw = Chem.RWMol()
    for el, _ in atoms:
        rw.AddAtom(Chem.Atom(el))
    m = rw.GetMol()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, (_, xyz) in enumerate(atoms):
        conf.SetAtomPosition(i, xyz)
    m.AddConformer(conf)
    rdDetermineBonds.DetermineConnectivity(m)
    sk = skeleton(m)
    sk.AddConformer(Chem.Conformer(m.GetConformer()), assignId=True)
    return sk


def rmsd_to_reference(ref_heavy_mol, atoms, max_matches=200000):
    """ref_heavy_mol: heavy-atom RDKit mol with 3D conformer (crystal). atoms: [(el,xyz)] of one pose.
    Returns (rmsd, n_matches) or (nan, 0) when graphs do not match."""
    ref = skeleton(ref_heavy_mol)
    ref_xyz = ref_heavy_mol.GetConformer().GetPositions()
    if len(atoms) != ref.GetNumAtoms():
        return float("nan"), 0
    pose = pose_graph(atoms)
    pose_xyz = pose.GetConformer().GetPositions()
    matches = pose.GetSubstructMatches(ref, uniquify=False, maxMatches=max_matches, useChirality=False)
    if not matches:
        return float("nan"), 0
    best = min(np.sqrt(np.mean(np.sum((pose_xyz[list(m)] - ref_xyz) ** 2, axis=1))) for m in matches)
    return float(best), len(matches)


def pose_graphs(text: str):
    """[(score, skeleton-with-conformer)] for every pose in a Vina output PDBQT.

    Poses written by Meeko carry the molecule's SMILES, so the exact bond graph is recovered with Meeko
    (needed for macrocycles: Meeko cuts one ring bond and Vina may place the two cut atoms apart, so
    distance-based connectivity would miss that bond). For other PDBQT files (Open Babel) the heavy-atom
    connectivity is inferred from distances."""
    if "REMARK SMILES" in text:
        from meeko import PDBQTMolecule, RDKitMolCreate
        pm = PDBQTMolecule(text, is_dlg=False, skip_typing=True)
        mol = RDKitMolCreate.from_pdbqt_mol(pm)[0]
        scores = [float(ln.split()[3]) for ln in text.splitlines() if ln.startswith("REMARK VINA RESULT")]
        heavy = Chem.RemoveHs(mol)
        out = []
        for cid in range(heavy.GetNumConformers()):
            sk = skeleton(heavy)
            conf = Chem.Conformer(heavy.GetConformer(cid)); sk.AddConformer(conf, assignId=True)
            out.append((scores[cid] if cid < len(scores) else None, sk))
        return out
    return [(s, pose_graph(a)) for s, a in parse_pdbqt_models(text)]


def rmsd_graph_to_reference(ref_heavy_mol, pose_sk, max_matches=200000):
    ref = skeleton(ref_heavy_mol)
    if pose_sk.GetNumAtoms() != ref.GetNumAtoms():
        return float("nan"), 0
    ref_xyz = ref_heavy_mol.GetConformer().GetPositions()
    pose_xyz = pose_sk.GetConformer().GetPositions()
    matches = pose_sk.GetSubstructMatches(ref, uniquify=False, maxMatches=max_matches, useChirality=False)
    if not matches:
        return float("nan"), 0
    return float(min(np.sqrt(np.mean(np.sum((pose_xyz[list(m)] - ref_xyz) ** 2, axis=1))) for m in matches)), len(matches)


# ───────────────────────────── chemically constrained analysis ─────────────────────────────
def _signed_volume(c, a, b, d):
    return float(np.linalg.det(np.array([a - c, b - c, d - c])))


def _dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n; w = b2 - np.dot(b2, b1n) * b1n
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1n, v), w), np.dot(v, w))))


def reference_stereo_elements(ref):
    """Tetrahedral centres (centre, 3 ordered heavy neighbours) and stereo double bonds (4 atoms) of the crystal ligand, perceived from 3D."""
    m = Chem.Mol(ref); Chem.AssignStereochemistryFrom3D(m)
    cen = []
    for idx, _ in Chem.FindMolChiralCenters(m, includeUnassigned=False, useLegacyImplementation=False):
        nb = sorted(n.GetIdx() for n in m.GetAtomWithIdx(idx).GetNeighbors())
        if len(nb) >= 3:
            cen.append((idx, nb[:3]))
    dbl = []
    for b in m.GetBonds():
        if b.GetBondType() == Chem.BondType.DOUBLE and b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ,
                                                                          Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS):
            sa = list(b.GetStereoAtoms())
            if len(sa) == 2:
                dbl.append((sa[0], b.GetBeginAtomIdx(), b.GetEndAtomIdx(), sa[1]))
    return cen, dbl


def _stereo_mismatch(rxyz, pxyz, mt, cen, dbl):
    n = 0
    for c, nb in cen:
        n += int(np.sign(_signed_volume(rxyz[c], *(rxyz[k] for k in nb))) != np.sign(_signed_volume(pxyz[mt[c]], *(pxyz[mt[k]] for k in nb))))
    for a0, a1, a2, a3 in dbl:
        cr = np.cos(np.radians(_dihedral(*(rxyz[i] for i in (a0, a1, a2, a3))))) > 0
        cp = np.cos(np.radians(_dihedral(*(pxyz[mt[i]] for i in (a0, a1, a2, a3))))) > 0
        n += int(cr != cp)
    return n


def _bond_diffs(ref, pose_heavy, mt):
    return sum(1 for b in ref.GetBonds()
               if (pb := pose_heavy.GetBondBetweenAtoms(mt[b.GetBeginAtomIdx()], mt[b.GetEndAtomIdx()])) is None or pb.GetBondType() != b.GetBondType())


def analyse_pose(ref, pose_heavy, mode, max_matches=200000, max_checked=20000):
    """ref: crystal heavy-atom mol (bond orders, 3D). pose_heavy: heavy-atom mol with one conformer.
    mode: 'meeko-graph' (bond orders recovered by Meeko: bond orders are part of the mapping constraint) or
          'distance-graph' (connectivity inferred from distances: element/adjacency constraint only, bond orders NOT verifiable).
    The atom mapping is chosen JOINTLY. All graph automorphism mappings are ranked by RMSD; the reported `rmsd` is the lowest-RMSD mapping that
    also (i) reproduces every bond order (meeko-graph only) and (ii) preserves every tetrahedral centre and stereo double bond of the crystal ligand.
    If no mapping satisfies the constraints, `constraint_satisfied` is 0, `rmsd` is the lowest RMSD among mappings with the fewest violations and
    `stereo_mismatch` / `chem_bond_diffs` give the violations of that mapping. `rmsd_unconstrained` is the lowest RMSD over all mappings (the plain minimum over all automorphisms, reported for comparison).
    Returns dict(rmsd, rmsd_unconstrained, constraint_satisfied, n_matches, status, reason, chem_bond_diffs, stereo_checked, stereo_mismatch, mapping_mode)."""
    out = dict(rmsd=float("nan"), rmsd_unconstrained=float("nan"), constraint_satisfied=0, n_matches=0, status="ok", reason="", chem_bond_diffs=None,
               stereo_checked=0, stereo_mismatch=0, mapping_mode=mode)
    ce = sorted(a.GetSymbol() for a in ref.GetAtoms()); pe = sorted(a.GetSymbol() for a in pose_heavy.GetAtoms())
    if ce != pe:
        from collections import Counter
        d_ = Counter(pe); d_.subtract(Counter(ce))
        out.update(status="composition_mismatch", reason="pose minus reference: " + ",".join(f"{k}{v:+d}" for k, v in d_.items() if v))
        return out
    pxyz = pose_heavy.GetConformer().GetPositions()
    dm = np.linalg.norm(pxyz[:, None] - pxyz[None], axis=2); np.fill_diagonal(dm, 9)
    if (dm < 0.5).any():
        out.update(status="duplicated_atoms", reason="two pose atoms closer than 0.5 A"); return out
    rsk = skeleton(ref); psk = skeleton(pose_heavy)
    matches = psk.GetSubstructMatches(rsk, uniquify=False, maxMatches=max_matches, useChirality=False)
    if not matches:
        out.update(status="graph_mismatch", reason="element/adjacency graph of the pose differs from the reference"); return out
    rxyz = ref.GetConformer().GetPositions()
    M = np.array(matches)
    errs = np.concatenate([np.sqrt(np.mean(np.sum((pxyz[M[i:i + 20000]] - rxyz[None]) ** 2, axis=2), axis=1)) for i in range(0, len(M), 20000)])
    order = np.argsort(errs, kind="stable")
    cen, dbl = reference_stereo_elements(ref)
    chosen = None; best_viol = None
    for rank, k in enumerate(order[:max_checked]):
        mt = matches[k]
        bd = _bond_diffs(ref, pose_heavy, mt) if mode == "meeko-graph" else 0
        sm = _stereo_mismatch(rxyz, pxyz, mt, cen, dbl)
        if bd == 0 and sm == 0:
            chosen = (k, bd, sm); break
        if best_viol is None or (bd + sm) < best_viol[0]:
            best_viol = (bd + sm, k, bd, sm)
    sat = chosen is not None
    if sat:
        k, bd, sm = chosen
    else:
        _, k, bd, sm = best_viol
    out.update(rmsd=float(errs[k]), rmsd_unconstrained=float(errs[order[0]]), constraint_satisfied=int(sat), n_matches=len(matches),
               chem_bond_diffs=bd if mode == "meeko-graph" else None, stereo_checked=len(cen) + len(dbl), stereo_mismatch=sm)
    return out


def pose_heavy_mols(text):
    """[(vina_score, heavy mol with one conformer, mode)] for every pose in a Vina output PDBQT."""
    scores = [float(ln.split()[3]) for ln in text.splitlines() if ln.startswith("REMARK VINA RESULT")]
    res = []
    if "REMARK SMILES" in text:
        from meeko import PDBQTMolecule, RDKitMolCreate
        pm = PDBQTMolecule(text, is_dlg=False, skip_typing=True)
        mol = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(pm)[0])
        for cid in range(mol.GetNumConformers()):
            m = Chem.Mol(mol, confId=cid) if False else Chem.Mol(mol)
            conf = Chem.Conformer(mol.GetConformer(cid)); m.RemoveAllConformers(); m.AddConformer(conf, assignId=True)
            res.append((scores[cid] if cid < len(scores) else None, m, "meeko-graph"))
    else:
        for sc, atoms in parse_pdbqt_models(text):
            rw = Chem.RWMol()
            for el, _ in atoms:
                rw.AddAtom(Chem.Atom(el))
            m = rw.GetMol(); conf = Chem.Conformer(m.GetNumAtoms())
            for i, (_, xyz) in enumerate(atoms):
                conf.SetAtomPosition(i, xyz)
            m.AddConformer(conf); rdDetermineBonds.DetermineConnectivity(m)
            res.append((sc, m, "distance-graph"))
    return res


def analyse_prepared(ref, pose_heavy, mode, max_matches=200000):
    """Chemical identity of a *prepared* (not docked) state against the crystal ligand, independent of position.
    Returns composition_ok, graph_ok (element/adjacency isomorphic), bond_diffs (min over mappings; None for distance-graph),
    stereo_checked and stereo_ok (True if at least one mapping reproduces every tetrahedral/double-bond configuration)."""
    out = dict(composition_ok=False, graph_ok=False, bond_diffs=None, stereo_checked=0, stereo_ok=None, n_components=len(Chem.GetMolFrags(pose_heavy)))
    if sorted(a.GetSymbol() for a in ref.GetAtoms()) != sorted(a.GetSymbol() for a in pose_heavy.GetAtoms()):
        return out
    out["composition_ok"] = True
    rsk, psk = skeleton(ref), skeleton(pose_heavy)
    matches = psk.GetSubstructMatches(rsk, uniquify=False, maxMatches=max_matches, useChirality=False)
    if not matches:
        return out
    out["graph_ok"] = True
    pxyz = pose_heavy.GetConformer().GetPositions(); rxyz = ref.GetConformer().GetPositions()
    if mode == "meeko-graph":
        out["bond_diffs"] = min(sum(1 for b in ref.GetBonds()
                                    if (pb := pose_heavy.GetBondBetweenAtoms(mt[b.GetBeginAtomIdx()], mt[b.GetEndAtomIdx()])) is None or pb.GetBondType() != b.GetBondType())
                                for mt in matches)
    cen, dbl = reference_stereo_elements(ref)
    out["stereo_checked"] = len(cen) + len(dbl)
    def mism(mt):
        n = 0
        for c, nb in cen:
            n += int(np.sign(_signed_volume(rxyz[c], *(rxyz[k] for k in nb))) != np.sign(_signed_volume(pxyz[mt[c]], *(pxyz[mt[k]] for k in nb))))
        for a0, a1, a2, a3 in dbl:
            cr = np.cos(np.radians(_dihedral(*(rxyz[i] for i in (a0, a1, a2, a3))))) > 0
            cp = np.cos(np.radians(_dihedral(*(pxyz[mt[i]] for i in (a0, a1, a2, a3))))) > 0
            n += int(cr != cp)
        return n
    out["stereo_ok"] = None if not out["stereo_checked"] else any(mism(mt) == 0 for mt in matches[:5000])
    return out
