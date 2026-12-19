#!/usr/bin/env python3
"""Vina determinism check: re-dock stored PDBQT inputs with the same seed/box/cpu and compare with the stored result.
Justifies docking each unique PDBQT file once and sharing the result between arms that produced the identical file.
Writes results/determinism_check.csv."""
import csv, os, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "results")
sys.path.insert(0, HERE)
from rdkit import Chem
man = {r["complex_id"]: r for r in csv.DictReader(open(os.path.join(HERE, "manifest_rcsb.csv")))}
rows = []
for cid in ("1UW6_NCT", "5X72_P59", "3MXF_JQ1", "1M17_AQ4"):
    prep = [r for r in csv.DictReader(open(os.path.join(RES, "prep.csv"))) if r["complex"] == cid and r["arm"] == "ILP_default" and r["variant"] == "canonical" and r["repeat"] == "1"][0]
    h = prep["state_hashes"].split("|")[0]
    ref = Chem.RemoveHs(Chem.MolFromMolFile(os.path.join(HERE, man[cid]["reference_ligand"]), removeHs=False)); c = ref.GetConformer().GetPositions().mean(0); box = man[cid]["box"]
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "o.pdbqt")
        subprocess.run(["vina", "--receptor", os.path.join(HERE, man[cid]["receptor_pdbqt"]), "--ligand", os.path.join(RES, "pdbqt", cid, f"{h}.pdbqt"), "--center_x", f"{c[0]:.3f}", "--center_y", f"{c[1]:.3f}", "--center_z", f"{c[2]:.3f}",
                        "--size_x", box, "--size_y", box, "--size_z", box, "--exhaustiveness", "8", "--num_modes", "9", "--cpu", "1", "--seed", "1", "--out", out], capture_output=True)
        a = open(out).read(); b = open(os.path.join(RES, "pdbqt", cid, f"{h}_s1_out.pdbqt")).read()
    sc = lambda t: [l for l in t.splitlines() if l.startswith("REMARK VINA RESULT")]
    rows.append(dict(complex=cid, file_hash=h, identical_output_text=a == b, identical_scores=sc(a) == sc(b)))
with open(os.path.join(RES, "determinism_check.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print(rows); sys.exit(0 if all(r["identical_output_text"] for r in rows) else 1)
