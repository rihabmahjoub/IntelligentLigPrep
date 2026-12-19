#!/usr/bin/env python3
"""IntelligentLigPrep redocking benchmark on real RCSB complexes (no synthetic data).

Stages (resumable; each writes to benchmarks/results/):
  python benchmarks/run_benchmark.py prep            # ligand preparation for every arm/input variant -> prep.csv, pdbqt/<complex>/<sha>.pdbqt
  python benchmarks/run_benchmark.py plan            # prints the unique docking jobs and an estimate
  python benchmarks/run_benchmark.py dock [--workers 2]   # Vina for every unique (complex, PDBQT file, seed) -> dock.csv, poses in pdbqt/
Pose analysis (RMSD, chemistry, stereo) is a separate, re-runnable stage: analyze_poses.py.

Design points
  * The only source of ligand structure is the crystal ligand of the entry; every input SMILES is derived from it.
  * Identical PDBQT files (same SHA-256) are docked once per seed and the result is shared by every arm that produced that file
    (Vina is deterministic for a fixed seed and cpu=1; verified in results/determinism_check.csv).
"""
from __future__ import annotations
import argparse, csv, hashlib, os, random, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
import arms
from ligprep import core

RES = os.path.join(HERE, "results"); PQ = os.path.join(RES, "pdbqt")
ARMS = ["ILP_default", "ILP_protomer", "ILP_tautomer", "ILP_stereo", "ILP_combined", "RDKit_Meeko_naive", "OpenBabel", "GypsumDL_Meeko"]
SEEDS_FULL = [1, 2, 3]
# arms evaluated with 3 Vina seeds on the canonical input; the others (state ensembles, much more docking) with seed 1 only
FULL_SEED_ARMS = {"ILP_default", "RDKit_Meeko_naive", "OpenBabel", "Crystal_control"}


ROBUST_ARMS = {"ILP_default", "RDKit_Meeko_naive", "OpenBabel"}   # input-variant robustness is also docked for these; the state-ensemble arms are
                                                                   # evaluated on the canonical input only (their other variants are compared at file level)


BIG = {"6O0K_LBM", "5LOF_70R", "4LVT_1XJ"}      # 57-65 heavy atoms: 5-8 min per Vina run on the 2-core machine -> reduced replicate design
BIG_FULL_SEED_ARMS = {"ILP_default", "Crystal_control"}


def seeds_for(arm, variant, cid=""):
    """Vina seeds per (arm, input variant). Small/medium ligands: 3 seeds for the single-state arms on the canonical input.
    The three largest ligands: 3 seeds only for ILP_default and the crystal control (compute budget); input variants of these ligands are
    compared at the file level only. The number of seeds behind every number is reported in the tables."""
    if variant not in ("canonical", "crystal"):
        return [] if (arm not in ROBUST_ARMS or cid in BIG) else [1]
    full = BIG_FULL_SEED_ARMS if cid in BIG else FULL_SEED_ARMS
    return SEEDS_FULL if arm in full else [1]


def tier(arm, variant, seed):
    """Docking priority: 0 = focal arm + control, seed 1; 1 = other arms, canonical, seed 1; 2 = extra seeds; 3 = input-variant robustness."""
    if variant not in ("canonical", "crystal"):
        return 3
    if seed != 1:
        return 2
    return 0 if arm in ("ILP_default", "Crystal_control") else 1


def read_ref(path):
    m = Chem.MolFromMolFile(path, removeHs=False)
    if m is None:
        raise RuntimeError(f"cannot read {path}")
    return m


def variants_for(row, ref_h):
    """Input representations, all derived from the crystal ligand."""
    ref = Chem.RemoveHs(ref_h)
    parent_mol = core.standardize(Chem.MolToSmiles(ref))[1]
    canon = Chem.MolToSmiles(parent_mol)
    v = {"canonical": canon}
    rnd = Chem.MolFromSmiles(canon); idx = list(range(rnd.GetNumAtoms())); random.Random(7).shuffle(idx)
    v["randomised_order"] = Chem.MolToSmiles(Chem.RenumberAtoms(rnd, idx), canonical=False)
    basic = Chem.MolFromSmarts("[NX3;H0,H1,H2;!$(N-[C,S,P]=[O,S,N]);!$(N-a);!$(N-N);!$(N=*)]")
    if parent_mol.HasSubstructMatch(basic):
        v["salt_form"] = canon + (".CS(=O)(=O)O" if row["complex_id"].startswith(("1IEP", "2HYY")) else ".Cl")
    if Chem.FindMolChiralCenters(parent_mol, includeUnassigned=False, useLegacyImplementation=False):
        v["stereo_stripped"] = Chem.MolToSmiles(parent_mol, isomericSmiles=False)
    return v


def prep_job(args):
    cid, variant, arm, smiles, ref_file, repeat = args
    if arm.startswith("ILP_"):
        st, info = arms.arm_ilp(smiles, 42, arm[4:])
    elif arm == "RDKit_Meeko_naive":
        st, info = arms.arm_naive(smiles, 42)
    elif arm == "OpenBabel":
        st, info = arms.arm_obabel(smiles, 42)
    elif arm == "GypsumDL_Meeko":
        st, info = arms.arm_gypsum(smiles, 42)
    else:
        st, info = arms.arm_crystal(read_ref(ref_file))
    hashes = [hashlib.sha256(t.encode()).hexdigest()[:16] for _, t in st]
    info = dict(info); info["runtime_s"] = round(info["runtime_s"], 3); info.setdefault("truncated", 0)
    return dict(complex=cid, variant=variant, arm=arm, repeat=repeat, input_smiles=smiles, **info,
                state_labels="|".join(l for l, _ in st), state_hashes="|".join(hashes)), st, hashes


def append(path, rows):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        if new:
            w.writeheader()
        w.writerows(rows)


def load_manifest(path):
    return list(csv.DictReader(open(path)))


def stage_prep(a):
    os.makedirs(PQ, exist_ok=True)
    rows = load_manifest(a.manifest)
    prep_csv = os.path.join(RES, "prep.csv")
    done = {(r["complex"], r["variant"], r["arm"], r["repeat"]) for r in csv.DictReader(open(prep_csv))} if os.path.exists(prep_csv) else set()
    jobs = []
    for row in rows:
        ref_file = os.path.join(HERE, row["reference_ligand"]); ref_h = read_ref(ref_file)
        for vname, smi in variants_for(row, ref_h).items():
            for arm in ARMS:
                for rep in (["1", "2"] if vname == "canonical" else ["1"]):     # repeat 2 on canonical input = determinism check
                    if (row["complex_id"], vname, arm, rep) not in done:
                        jobs.append((row["complex_id"], vname, arm, smi, ref_file, rep))
        if (row["complex_id"], "crystal", "Crystal_control", "1") not in done:
            jobs.append((row["complex_id"], "crystal", "Crystal_control", "", ref_file, "1"))
    print(f"[prep] {len(jobs)} jobs", flush=True)
    for j in jobs:                                    # sequential: per-job runtimes are not distorted by CPU contention
        info, st, hashes = prep_job(j)
        d = os.path.join(PQ, j[0]); os.makedirs(d, exist_ok=True)
        for (lab, txt), h in zip(st, hashes):
            open(os.path.join(d, f"{h}.pdbqt"), "w").write(txt)
        append(prep_csv, [info])
        print("[prep]", j[0], j[1], j[2], j[-1], info["n_states"], info["runtime_s"], info["error"][:70], flush=True)
    print("PREP DONE", flush=True)


def plan_jobs(a):
    rows = {r["complex_id"]: r for r in load_manifest(a.manifest)}
    need = {}                                          # (complex, hash, seed) -> best (lowest) priority tier
    for r in csv.DictReader(open(os.path.join(RES, "prep.csv"))):
        if r["repeat"] != "1" or not r["state_hashes"] or r["complex"] not in rows:
            continue
        for h in r["state_hashes"].split("|"):
            for sd in seeds_for(r["arm"], r["variant"], r["complex"]):
                k = (r["complex"], h, sd); need[k] = min(need.get(k, 9), tier(r["arm"], r["variant"], sd))
    done = set()
    p = os.path.join(RES, "dock.csv")
    if os.path.exists(p):
        done = {(r["complex"], r["hash"], r["seed"]) for r in csv.DictReader(open(p))}
    jobs = [(c, h, s) for (c, h, s) in need if (c, h, str(s)) not in done and need[(c, h, s)] <= a.max_tier]
    jobs.sort(key=lambda j: (need[j], -float(rows[j[0]]["box"])))
    return rows, need, jobs


def dock_job(args):
    cid, h, seed, rec, centre, box, exh = args
    inp = os.path.join(PQ, cid, f"{h}.pdbqt"); out = os.path.join(PQ, cid, f"{h}_s{seed}_out.pdbqt")
    t = time.time()
    r = subprocess.run(["vina", "--receptor", rec, "--ligand", inp, "--center_x", f"{centre[0]:.3f}", "--center_y", f"{centre[1]:.3f}",
                        "--center_z", f"{centre[2]:.3f}", "--size_x", str(box), "--size_y", str(box), "--size_z", str(box),
                        "--exhaustiveness", str(exh), "--num_modes", "9", "--cpu", "1", "--seed", str(seed), "--out", out],
                       capture_output=True, text=True)
    dt = time.time() - t
    row = dict(complex=cid, hash=h, seed=seed, dock_s=round(dt, 2), status="ok", error="", n_poses=0, top_score="")
    if r.returncode != 0 or not os.path.exists(out):
        row.update(status="vina_error", error=(r.stdout + r.stderr)[-200:].replace("\n", " "))
        return row
    sc = [float(l.split()[3]) for l in open(out) if l.startswith("REMARK VINA RESULT")]
    row.update(n_poses=len(sc), top_score=sc[0] if sc else "")
    return row


def stage_dock(a):
    rows, need, jobs = plan_jobs(a)
    meta = {}
    for cid, row in rows.items():
        ref_h = read_ref(os.path.join(HERE, row["reference_ligand"]))
        ctr = Chem.RemoveHs(ref_h).GetConformer().GetPositions().mean(0)
        meta[cid] = (os.path.join(HERE, row["receptor_pdbqt"]), ctr, float(row["box"]))
    print(f"[dock] {len(jobs)} unique jobs", flush=True)
    dock_csv = os.path.join(RES, "dock.csv"); buf = []
    with ProcessPoolExecutor(a.workers) as ex:
        futs = [ex.submit(dock_job, (c, h, s, *meta[c], a.exhaustiveness)) for c, h, s in jobs]
        for k, f in enumerate(as_completed(futs), 1):
            buf.append(f.result())
            if len(buf) >= 3 or k == len(futs):
                append(dock_csv, buf); buf = []
            if k % 10 == 0:
                print(f"[dock] {k}/{len(futs)}", flush=True)
    print("DOCK DONE", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["prep", "plan", "dock"])
    ap.add_argument("--workers", type=int, default=2); ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--max-tier", type=int, default=3); ap.add_argument("--manifest", default=os.path.join(HERE, "manifest_rcsb.csv"))
    a = ap.parse_args()
    os.makedirs(RES, exist_ok=True)
    if a.stage == "prep":
        stage_prep(a)
    elif a.stage == "plan":
        rows, need, jobs = plan_jobs(a)
        import collections
        print(f"unique (file, seed) docking jobs: {len(need)}; still to run (tier <= {a.max_tier}): {len(jobs)}")
        print("by tier:", dict(collections.Counter(need[(c, h, s)] for c, h, s in jobs)))
        print("by complex:", dict(collections.Counter(c for c, _, _ in jobs)))
    else:
        stage_dock(a)


if __name__ == "__main__":
    main()
