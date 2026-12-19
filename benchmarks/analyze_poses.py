#!/usr/bin/env python3
"""Pose analysis: RMSD, chemistry and stereo checks for every docked pose; per-arm outcomes.

poses.csv    one row per unique (complex, PDBQT hash, seed): top-1 and best-of-9 symmetry-aware heavy-atom RMSD, mapping status, stereo.
outcomes.csv one row per (complex, input variant, arm, Vina seed): the state with the best Vina score is the arm's top-1 prediction.
Failures (preparation, Vina, mapping, stereo) are kept as rows with failure_reason; nothing is dropped.
"""
import csv, os, sys
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import rmsd
from run_benchmark import seeds_for
RES = os.path.join(HERE, "results"); PQ = os.path.join(RES, "pdbqt")
THRESH = 2.0


def main():
    man = {r["complex_id"]: r for r in csv.DictReader(open(os.path.join(HERE, "manifest_rcsb.csv")))}
    refs = {c: Chem.RemoveHs(Chem.MolFromMolFile(os.path.join(HERE, r["reference_ligand"]), removeHs=False)) for c, r in man.items()}
    dock = {(r["complex"], r["hash"], int(r["seed"])): r for r in csv.DictReader(open(os.path.join(RES, "dock.csv")))}
    poses = {}
    for (c, h, s), d in dock.items():
        row = dict(complex=c, hash=h, seed=s, dock_s=d["dock_s"], vina_status=d["status"], vina_error=d["error"], top_score=d["top_score"],
                   rmsd_top1="", rmsd_unconstrained_top1="", constraint_satisfied="", rmsd_best9="", pose_status="", pose_reason="", stereo_checked="", stereo_mismatch="", bond_diffs="", mapping_mode="", n_matches="")
        if d["status"] == "ok":
            try:
                text = open(os.path.join(PQ, c, f"{h}_s{s}_out.pdbqt")).read()
                res = [rmsd.analyse_pose(refs[c], m, mode) for _, m, mode in rmsd.pose_heavy_mols(text)]
                a = res[0]
                fin = [x["rmsd"] for x in res if x["status"] == "ok"]
                row.update(rmsd_top1=round(a["rmsd"], 3) if a["rmsd"] == a["rmsd"] else "", rmsd_unconstrained_top1=round(a["rmsd_unconstrained"], 3) if a["rmsd_unconstrained"] == a["rmsd_unconstrained"] else "", constraint_satisfied=a["constraint_satisfied"], rmsd_best9=round(min(fin), 3) if fin else "", pose_status=a["status"],
                           pose_reason=a["reason"], stereo_checked=a["stereo_checked"], stereo_mismatch=a["stereo_mismatch"],
                           bond_diffs="" if a["chem_bond_diffs"] is None else a["chem_bond_diffs"], mapping_mode=a["mapping_mode"], n_matches=a["n_matches"])
            except Exception as e:                  # noqa: BLE001
                row.update(pose_status="analysis_error", pose_reason=str(e)[:150])
        poses[(c, h, s)] = row
    with open(os.path.join(RES, "poses.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(next(iter(poses.values())).keys())); w.writeheader(); w.writerows(poses.values())

    outcomes = []
    for p in csv.DictReader(open(os.path.join(RES, "prep.csv"))):
        if p["repeat"] != "1" or p["complex"] not in refs:
            continue
        c, v, arm = p["complex"], p["variant"], p["arm"]
        labs = p["state_labels"].split("|") if p["state_hashes"] else []; hs = p["state_hashes"].split("|") if p["state_hashes"] else []
        for s in seeds_for(arm, v, c):
            o = dict(complex=c, variant=v, arm=arm, seed=s, n_states=len(hs), prep_runtime_s=p["runtime_s"], selected_state="", selected_hash="", score="", rmsd_top1="",
                     best_state_rmsd="", stereo_mismatch="", bond_diffs="", dock_s_total="", success_rmsd=0, success_strict=0, failure_reason="")
            if not hs:
                o["failure_reason"] = "prep_failure: " + p["error"][:80]; outcomes.append(o); continue
            rows = [(lab, h, poses.get((c, h, s))) for lab, h in zip(labs, hs)]
            o["dock_s_total"] = round(sum(float(r["dock_s"]) for _, _, r in rows if r), 1)
            okrows = [(l, h, r) for l, h, r in rows if r and r["vina_status"] == "ok" and r["top_score"] != ""]
            if not okrows:
                o["failure_reason"] = "vina_failure: " + (next((r["vina_error"] for _, _, r in rows if r and r["vina_error"]), "no docking result")[:80]); outcomes.append(o); continue
            lab, h, r = min(okrows, key=lambda t: float(t[2]["top_score"]))
            o.update(selected_state=lab, selected_hash=h, score=r["top_score"], rmsd_top1=r["rmsd_top1"], stereo_mismatch=r["stereo_mismatch"], bond_diffs=r["bond_diffs"])
            allr = [float(x["rmsd_top1"]) for _, _, x in okrows if x["rmsd_top1"] != ""]
            o["best_state_rmsd"] = round(min(allr), 3) if allr else ""
            if len(okrows) < len(rows):
                o["failure_reason"] = "incomplete: some states not docked"
            if r["pose_status"] != "ok":
                o["failure_reason"] = f"pose_{r['pose_status']}: {r['pose_reason']}"[:120]
            else:
                rm = float(r["rmsd_top1"]); st = int(r["stereo_mismatch"] or 0)
                bdf = int(float(r["bond_diffs"])) if r["bond_diffs"] != "" else 0       # bond orders verifiable for Meeko-graph poses only
                o["success_rmsd"] = int(rm <= THRESH); o["success_strict"] = int(rm <= THRESH and st == 0 and bdf == 0)   # strict = chemically identical to the crystal ligand (stereo + bond orders)
                if rm > THRESH:
                    o["failure_reason"] = "rmsd_above_2A"
                elif st:
                    o["failure_reason"] = "stereo_mismatch"
                elif bdf:
                    o["failure_reason"] = "bond_order_mismatch"
            outcomes.append(o)
    with open(os.path.join(RES, "outcomes.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(outcomes[0].keys())); w.writeheader(); w.writerows(outcomes)
    print(len(poses), "poses analysed;", len(outcomes), "outcomes")


if __name__ == "__main__":
    main()
