#!/usr/bin/env python3
"""Atom-mapping / RMSD audit. Uses only the real crystal ligands of the benchmark entries.

Positive control : the crystal ligand, written to PDBQT by Meeko and re-read as a 'pose', must give RMSD 0, no composition, bond-order or
                   stereo discrepancy, also after a random re-ordering of its atoms (tests the symmetry-/order-independent mapping).
Negative controls (perturbations of the same real coordinates; used only to prove that the checker detects the error, never in results):
                   mirror image -> stereo mismatch (chiral ligands); P59 pose vs P69 reference (the two real enantiomers) -> stereo mismatch;
                   a pose of another complex -> composition/graph mismatch; one atom deleted -> composition mismatch;
                   one carbon moved onto another carbon -> duplicated atoms.
Writes results/mapping_audit.csv and exits non-zero if any control behaves unexpectedly.
"""
import csv, os, random, sys
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import arms, rmsd


def load(cid):
    return Chem.RemoveHs(Chem.MolFromMolFile(os.path.join(HERE, "data", "rcsb", cid, "reference_ligand.sdf"), removeHs=False))


def pose_of(mol, perturb=None):
    st, _ = arms.arm_crystal(Chem.AddHs(mol, addCoords=True))
    txt = st[0][1]
    pm = rmsd.pose_heavy_mols(txt)
    return pm[0][1]


def main():
    ids = sorted(os.listdir(os.path.join(HERE, "data", "rcsb")))
    refs = {c: load(c) for c in ids}
    rows, bad = [], 0
    def rec(cid, test, res, expect):
        nonlocal bad
        ok = expect(res)
        bad += (not ok)
        rows.append(dict(complex=cid, test=test, rmsd=round(res["rmsd"], 4) if res["rmsd"] == res["rmsd"] else "", status=res["status"], reason=res["reason"],
                         n_matches=res["n_matches"], bond_diffs=res["chem_bond_diffs"], stereo_checked=res["stereo_checked"], stereo_mismatch=res["stereo_mismatch"],
                         expected_behaviour="as expected" if ok else "UNEXPECTED"))
    for cid, ref in refs.items():
        p = pose_of(ref)
        rec(cid, "positive: crystal ligand via Meeko PDBQT", rmsd.analyse_pose(ref, p, "meeko-graph"),
            lambda r: r["status"] == "ok" and r["rmsd"] < 0.02 and r["stereo_mismatch"] == 0 and r["chem_bond_diffs"] == 0)
        idx = list(range(ref.GetNumAtoms())); random.Random(3).shuffle(idx)
        ref_shuf = Chem.RenumberAtoms(ref, idx)
        rec(cid, "positive: reference atoms re-ordered", rmsd.analyse_pose(ref_shuf, p, "meeko-graph"),
            lambda r: r["status"] == "ok" and r["rmsd"] < 0.02 and r["stereo_mismatch"] == 0)
        # mirror image
        mir = Chem.Mol(p); conf = mir.GetConformer(); X = conf.GetPositions(); X[:, 0] *= -1
        for i, x in enumerate(X):
            conf.SetAtomPosition(i, x.tolist())
        n_ster = rmsd.analyse_pose(ref, p, "meeko-graph")["stereo_checked"]
        rec(cid, "negative: mirror-image pose", rmsd.analyse_pose(ref, mir, "meeko-graph"),
            lambda r, n=n_ster: (r["stereo_mismatch"] > 0) if n else (r["stereo_mismatch"] == 0))
        # one atom deleted
        rw = Chem.RWMol(p); rw.RemoveAtom(0)
        rec(cid, "negative: one heavy atom deleted", rmsd.analyse_pose(ref, rw.GetMol(), "distance-graph"), lambda r: r["status"] == "composition_mismatch")
        # carbon moved onto another carbon
        cs = [a.GetIdx() for a in p.GetAtoms() if a.GetAtomicNum() == 6][:2]
        q = Chem.Mol(p); qc = q.GetConformer(); qc.SetAtomPosition(cs[1], qc.GetAtomPosition(cs[0]))
        rec(cid, "negative: two carbons on the same position", rmsd.analyse_pose(ref, q, "distance-graph"), lambda r: r["status"] == "duplicated_atoms")
    if "5X72_P59" in refs and "5X72_P69" in refs:
        rec("5X72_P59/P69", "negative: P59 pose vs P69 reference (real enantiomer pair)", rmsd.analyse_pose(refs["5X72_P69"], pose_of(refs["5X72_P59"]), "meeko-graph"),
            lambda r: r["stereo_mismatch"] > 0)
    rec("5X72_P59/3MXF_JQ1", "negative: pose of another complex", rmsd.analyse_pose(refs["3MXF_JQ1"], pose_of(refs["5X72_P59"]), "meeko-graph"),
        lambda r: r["status"] in ("composition_mismatch", "graph_mismatch"))
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "mapping_audit.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} controls, {bad} unexpected")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
