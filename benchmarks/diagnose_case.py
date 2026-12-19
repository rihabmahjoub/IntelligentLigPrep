#!/usr/bin/env python3
"""Diagnose one benchmark case (e.g. 5LOF_70R, 1M17_AQ4) WITHOUT touching results/.  Run it yourself on a machine with Vina:

    python diagnose_case.py 5LOF_70R --seeds 5 --workers 2 --out diagnostics/5LOF_70R

It separates three possible causes of a failed redocking and writes diagnostics/<case>/report.md + CSV files:

 D1  scoring vs search      Vina --score_only and --local_only on the crystal pose, compared with the best score reached when docking.
                            crystal pose scores WORSE (higher) than the docked decoy   -> scoring-function / receptor problem (not search)
                            crystal pose scores BETTER than anything docking finds     -> search problem (exhaustiveness, box)
 D2  search settings        crystal-ligand control and the ILP default state docked with exhaustiveness 8 / 32 and box = current / current+10 A, N seeds.
 D3  ligand protonation     the formal charge / SMILES of the state that each arm sent to Vina (read from the existing PDBQT REMARK SMILES),
                            and the same ligand docked as the neutral input form (RDKit+Meeko) vs the ILP default state.
 D4  receptor environment   closest ligand-receptor heavy-atom distances in the crystal pose (clash test with the prepared receptor), number of receptor atoms
                            within 4.5 A, polymer chains/ symmetry contacts excluded (from info.json).
Nothing here modifies the benchmark; the output is evidence for the Discussion, not a new result table.
"""
import argparse, csv, itertools, json, os, re, subprocess, sys, tempfile
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from rdkit import Chem
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import rmsd, arms

RES = os.path.join(HERE, "results")


def vina(rec, lig, centre, box, exh, seed, out=None, mode="dock", cpu=1):
    cmd = ["vina", "--receptor", rec, "--ligand", lig, "--center_x", f"{centre[0]:.3f}", "--center_y", f"{centre[1]:.3f}", "--center_z", f"{centre[2]:.3f}",
           "--size_x", str(box), "--size_y", str(box), "--size_z", str(box), "--cpu", str(cpu), "--seed", str(seed)]
    if mode == "dock":
        cmd += ["--exhaustiveness", str(exh), "--num_modes", "9", "--out", out]
    elif mode == "score_only":
        cmd += ["--score_only"]
    elif mode == "local_only":
        cmd += ["--local_only", "--out", out]
    r = subprocess.run(cmd, capture_output=True, text=True)
    return r.stdout + r.stderr


def md(df):
    return "| " + " | ".join(map(str, df.columns)) + " |\n|" + "|".join("---" for _ in df.columns) + "|\n" + "\n".join("| " + " | ".join(map(str, r)) + " |" for r in df.values)


def affinity(text):
    m = re.search(r"Estimated Free Energy of Binding\s*:\s*(-?[\d.]+)", text) or re.search(r"Affinity:\s*(-?[\d.]+)", text)
    return float(m.group(1)) if m else None


def job(a):
    name, rec, lig, centre, box, exh, seed, outdir, ref = a
    out = os.path.join(outdir, f"{name}_b{box:g}_e{exh}_s{seed}_out.pdbqt")
    vina(rec, lig, centre, box, exh, seed, out)
    text = open(out).read()
    poses = rmsd.pose_heavy_mols(text)
    res = rmsd.analyse_pose(ref, poses[0][1], poses[0][2])
    sc = poses[0][0]
    best_any = min((rmsd.analyse_pose(ref, m, md)["rmsd"] for _, m, md in poses), default=float("nan"))
    return dict(ligand=name, box=box, exhaustiveness=exh, seed=seed, top1_score=sc, top1_rmsd=round(res["rmsd"], 2), best_of_9_rmsd=round(best_any, 2),
                constraint_satisfied=res["constraint_satisfied"])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("case"); ap.add_argument("--seeds", type=int, default=5); ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out", default=None); ap.add_argument("--skip-search-grid", action="store_true", help="only D1, D3, D4 (fast)")
    a = ap.parse_args(); c = a.case; out = a.out or os.path.join(HERE, "diagnostics", c); os.makedirs(out, exist_ok=True)
    man = {r["complex_id"]: r for r in csv.DictReader(open(os.path.join(HERE, "manifest_rcsb.csv")))}[c]
    rec = os.path.join(HERE, man["receptor_pdbqt"]); box0 = float(man["box"])
    ref_h = Chem.MolFromMolFile(os.path.join(HERE, man["reference_ligand"]), removeHs=False); ref = Chem.RemoveHs(ref_h)
    centre = ref.GetConformer().GetPositions().mean(0)
    info = json.load(open(os.path.join(HERE, "data", "rcsb", c, "info.json")))
    rep = [f"# Diagnostics for {c}\n"]
    # ---- ligand inputs
    ctl_txt = arms.arm_crystal(ref_h)[0][0][1]
    import pandas as pd
    prep = pd.read_csv(os.path.join(RES, "prep.csv")); p = prep[(prep.complex == c) & (prep.variant == "canonical") & (prep.repeat == 1)].set_index("arm")
    smi_in = p.input_smiles.iloc[0]
    files = {"crystal_control": ctl_txt}
    for arm in ["ILP_default", "RDKit_Meeko_naive"]:
        h = str(p.loc[arm, "state_hashes"]).split("|")[0]; files[arm] = open(os.path.join(RES, "pdbqt", c, f"{h}.pdbqt")).read()
    paths = {}
    for k, t in files.items():
        paths[k] = os.path.join(out, f"{k}.pdbqt"); open(paths[k], "w").write(t)
    # ---- D3 protonation
    rep.append("## D3  state sent to Vina by each route (REMARK SMILES in the PDBQT)\n")
    for k, t in files.items():
        sm = [l.split(" ", 2)[2] for l in t.splitlines() if l.startswith("REMARK SMILES ") and "IDX" not in l]
        m = Chem.MolFromSmiles(sm[0]) if sm else None
        rep.append(f"* **{k}**: `{sm[0] if sm else 'n/a'}`  formal charge {Chem.GetFormalCharge(m) if m else 'n/a'}")
    rep.append(f"\nInput SMILES of the benchmark: `{smi_in}`\n\nIf the ILP default state differs from the crystal-control/neutral state in charge, compare their redocking below: a difference that follows the charge state "
               "points at protonation (Vina has no explicit electrostatics; donor/acceptor typing changes), not at the docking box or receptor.\n")
    # ---- D4 receptor environment
    rxyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(rec) if l.startswith(("ATOM", "HETATM"))])
    lx = ref.GetConformer().GetPositions(); dmat = np.linalg.norm(lx[:, None] - rxyz[None], axis=2)
    rep.append("## D4  receptor environment of the crystal pose\n")
    rep.append(f"* closest ligand-receptor atom distance in the prepared receptor: {dmat.min():.2f} A (< 2.2 A would indicate a steric clash of the prepared receptor with the crystal pose)")
    rep.append(f"* receptor atoms within 4.5 A of the ligand: {(dmat.min(axis=0) < 4.5).sum()};  receptor chains used: {info['receptor_chains']};  atoms rebuilt: {info['missing_heavy_atoms_rebuilt']};  internal gaps not built: {info['internal_gaps_not_built']}")
    rep.append(f"* contact atoms from other chains/symmetry mates excluded from the receptor (see info.json, `contacts_excluded*`): "
               f"{ {k: v for k, v in info.items() if 'exclud' in k or 'symmetry' in k or 'other_chain' in k} }\n")
    # ---- D1 scoring vs search
    rep.append("## D1  scoring vs search (Vina scores in kcal/mol; lower = better)\n")
    d1 = []
    for k in ["crystal_control"]:                      # only the control carries the crystal coordinates
        so = affinity(vina(rec, paths[k], centre, box0, 8, 1, mode="score_only"))
        lo_out = os.path.join(out, f"{k}_local.pdbqt"); lo = affinity(vina(rec, paths[k], centre, box0, 8, 1, out=lo_out, mode="local_only"))
        d1.append(dict(ligand=k, input_pose_score=so, local_min_score=lo))
    pd.DataFrame(d1).to_csv(os.path.join(out, "D1_crystal_pose_scores.csv"), index=False)
    rep.append(md(pd.DataFrame(d1)))
    rep.append("\n`input_pose_score` = Vina score of the crystal pose as deposited (after hydrogen placement); `local_min_score` = after local minimisation. Compare with `median_top1_score` of the crystal_control rows in D2: a docked decoy scoring clearly better than the minimised crystal pose means the scoring function (or receptor preparation) prefers the decoy.\n")
    # ---- D2 search grid
    if not a.skip_search_grid:
        jobs = []
        for k in ["crystal_control", "ILP_default", "RDKit_Meeko_naive"]:
            for box, exh in itertools.product([box0, box0 + 10], [8, 32]):
                for s in range(1, a.seeds + 1):
                    jobs.append((k, rec, paths[k], centre, box, exh, s, out, ref))
        with ProcessPoolExecutor(a.workers) as ex:
            rows = list(ex.map(job, jobs))
        df = pd.DataFrame(rows); df.to_csv(os.path.join(out, "D2_search_grid.csv"), index=False)
        g = df.groupby(["ligand", "box", "exhaustiveness"]).agg(n=("seed", "size"), median_top1_rmsd=("top1_rmsd", "median"), min_top1_rmsd=("top1_rmsd", "min"),
                                                                 n_top1_le_2A=("top1_rmsd", lambda x: int((x <= 2).sum())), median_best_of_9=("best_of_9_rmsd", "median"),
                                                                 median_top1_score=("top1_score", "median")).reset_index()
        rep.append("## D2  search settings (each row: N seeds)\n")
        rep.append(md(g))
        rep.append("\nReading: if raising exhaustiveness/box rescues the crystal control, the benchmark protocol (exhaustiveness 8) was too weak for this ligand; "
                   "if the control still fails while `median_top1_score` is *better* than the crystal-pose score in D1, the scoring function prefers a decoy.\n")
    open(os.path.join(out, "report.md"), "w").write("\n".join(rep) + "\n"); print("\n".join(rep))


if __name__ == "__main__":
    main()
