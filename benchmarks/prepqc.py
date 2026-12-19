#!/usr/bin/env python3
"""Uniform, tool-independent structural QC of every prepared PDBQT in the benchmark.

All arms are judged by the same measurements on their PDBQT output, against the crystal ligand of the entry. A quantity that cannot be
measured for a given file is reported as NOT_ASSESSED, never as a pass.
Per state: parsed, atom types, torsion-tree syntax, single component, heavy-atom composition, element/adjacency graph, bond orders
(only when the PDBQT carries a Meeko molecular graph), stereo configuration (any mapping), clash, aromatic planarity (graph with bond orders only).
Output: results/prepqc.csv
"""
import csv, os, re, sys
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import rmsd
RES = os.path.join(HERE, "results"); PQ = os.path.join(RES, "pdbqt")
AD_TYPES = {"C", "A", "N", "NA", "NS", "OA", "OS", "S", "SA", "P", "F", "Cl", "CL", "Br", "BR", "I", "B", "Si", "SI", "HD", "HS", "H", "Mg", "Zn", "Fe", "Mn", "Ca", "Na", "K"}


def torsion_syntax(text):
    L = text.splitlines()
    nb, ne = sum(l.startswith("BRANCH") for l in L), sum(l.startswith("ENDBRANCH") for l in L)
    td = [int(l.split()[1]) for l in L if l.startswith("TORSDOF")]
    ok = nb == ne and sum(l.startswith("ROOT") for l in L) == 1 and sum(l.startswith("ENDROOT") for l in L) == 1 and len(td) == 1
    return ok, nb, (td[0] if td else None)


def qc_state(ref, text):
    r = dict(parsed=False, atom_types_ok=None, torsion_tree_ok=None, n_branch="", torsdof="", n_components="", composition_ok=None, graph_ok=None,
             bond_diffs="", stereo_checked="", stereo_ok="not_assessed", clash_min_A="", planarity_max_A="")
    try:
        mols = rmsd.pose_heavy_mols(text)
        mol, mode = mols[0][1], mols[0][2]
        r["parsed"] = True
    except Exception as e:                      # noqa: BLE001
        r["error"] = str(e)[:100]
        return r
    types = [l[77:79].strip() if len(l) >= 79 else l.split()[-1] for l in text.splitlines() if l.startswith(("ATOM", "HETATM"))]
    r["atom_types_ok"] = all(t in AD_TYPES or re.fullmatch(r"C?G\d", t) for t in types)
    ok, nb, td = torsion_syntax(text); r["torsion_tree_ok"], r["n_branch"], r["torsdof"] = ok, nb, td
    a = rmsd.analyse_prepared(ref, mol, mode)
    r.update(n_components=a["n_components"], composition_ok=a["composition_ok"], graph_ok=a["graph_ok"],
             bond_diffs="" if a["bond_diffs"] is None else a["bond_diffs"], stereo_checked=a["stereo_checked"],
             stereo_ok="not_assessed" if (not a["graph_ok"]) else ("no_stereo_in_reference" if a["stereo_ok"] is None else a["stereo_ok"]))
    xyz = mol.GetConformer().GetPositions(); dm = Chem.GetDistanceMatrix(rmsd.skeleton(mol))
    iu = np.triu_indices(len(xyz), 1); mask = dm[iu] >= 4
    if mask.any():
        r["clash_min_A"] = round(float(np.linalg.norm(xyz[:, None] - xyz[None], axis=2)[iu][mask].min()), 3)
    if mode == "meeko-graph":
        try:
            Chem.SanitizeMol(mol)
            dev = None
            for ring in mol.GetRingInfo().AtomRings():
                if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                    pts = xyz[list(ring)] - xyz[list(ring)].mean(0); n = np.linalg.svd(pts)[2][-1]
                    dev = max(dev or 0.0, float(np.abs(pts @ n).max()))
            r["planarity_max_A"] = "no_aromatic_ring" if dev is None else round(dev, 3)
        except Exception:                       # noqa: BLE001
            r["planarity_max_A"] = "not_assessed"
    else:
        r["planarity_max_A"] = "not_assessed"
    return r


def main():
    import csv as _c
    man = {r["complex_id"]: r for r in _c.DictReader(open(os.path.join(HERE, "manifest_rcsb.csv")))}
    refs = {c: Chem.RemoveHs(Chem.MolFromMolFile(os.path.join(HERE, r["reference_ligand"]), removeHs=False)) for c, r in man.items()}
    rows = []
    for p in _c.DictReader(open(os.path.join(RES, "prep.csv"))):
        if p["repeat"] != "1" or p["complex"] not in refs:
            continue
        base = dict(complex=p["complex"], variant=p["variant"], arm=p["arm"], prep_ok=int(bool(p["state_hashes"])), n_states=p["n_states"], prep_error=p["error"])
        if not p["state_hashes"]:
            rows.append(dict(base, state="", hash="")); continue
        for lab, h in zip(p["state_labels"].split("|"), p["state_hashes"].split("|")):
            text = open(os.path.join(PQ, p["complex"], f"{h}.pdbqt")).read()
            rows.append(dict(base, state=lab, hash=h, **qc_state(refs[p["complex"]], text)))
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(os.path.join(RES, "prepqc.csv"), "w", newline="") as f:
        w = _c.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print(len(rows), "states")


if __name__ == "__main__":
    main()
