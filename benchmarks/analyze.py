#!/usr/bin/env python3
"""Statistics and tables for the redocking benchmark (writes results/tables/*.csv and results/summary.json).

Units of analysis
  * ligand case  = one crystal ligand copy (9 cases from 8 PDB entries; 5X72_P59 and 5X72_P69 share one entry and one receptor);
  * Vina seeds   = technical replicates of one case (never counted as independent observations);
  * a case counts as 'redocked' by an arm when the majority of that arm's seeds give a top-1 pose within 2 A (1 seed: that seed).
No confidence intervals are computed over pooled runs. Paired comparisons use exact tests on the 9 cases and are reported as exploratory.
"""
import json, os, glob
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "results"); T = os.path.join(RES, "tables"); os.makedirs(T, exist_ok=True)
ARMS = ["ILP_default", "ILP_protomer", "ILP_tautomer", "ILP_stereo", "ILP_combined", "RDKit_Meeko_naive", "GypsumDL_Meeko", "OpenBabel"]
CONTROL = "Crystal_control"; THRESH = 2.0


def load():
    o = pd.read_csv(os.path.join(RES, "outcomes.csv")); p = pd.read_csv(os.path.join(RES, "prep.csv"))
    q = pd.read_csv(os.path.join(RES, "prepqc.csv")) if os.path.exists(os.path.join(RES, "prepqc.csv")) else None
    return o, p, q


def entry_of(cid):
    return cid.split("_")[0]


def case_table(o, variant="canonical", strict=False):
    d = o[(o.variant == variant) | (o.arm == CONTROL)].copy()
    d["ok"] = d["success_strict" if strict else "success_rmsd"]
    d["rmsd"] = pd.to_numeric(d.rmsd_top1, errors="coerce")
    g = d.groupby(["complex", "arm"]).agg(n_seeds=("seed", "nunique"), n_success=("ok", "sum"), median_rmsd=("rmsd", "median"),
                                          min_rmsd=("rmsd", "min"), max_rmsd=("rmsd", "max"), n_failed_jobs=("failure_reason", lambda s: int(s.fillna("").str.startswith(("prep_", "vina_", "pose_")).sum()))).reset_index()
    g["case_success"] = (g.n_success / g.n_seeds > 0.5).astype(int)
    g["seed_concordant"] = ((g.n_success == 0) | (g.n_success == g.n_seeds)).astype(int)
    return g


def main():
    o, p, q = load()
    cases = sorted(o.complex.unique()); n_cases = len(cases)
    S = {}
    # ---- crystal control validity (pre-declared: control redocks within 2 A in the majority of its 3 seeds)
    ct = case_table(o); ctl = ct[ct.arm == CONTROL].set_index("complex")
    valid = [c for c in cases if c in ctl.index and ctl.loc[c, "case_success"] == 1]
    S["control_valid_cases"] = valid; S["control_failed_cases"] = [c for c in cases if c not in valid]
    ctl.reset_index().to_csv(os.path.join(T, "T4_crystal_control.csv"), index=False)
    # ---- per-case / per-arm table (supplementary S1)
    pc = ct[ct.arm != CONTROL]
    pc = pc.assign(control_valid=pc.complex.isin(valid).astype(int))
    pc.to_csv(os.path.join(T, "S1_per_case_per_arm.csv"), index=False)
    # per-entry view (S6): 5X72 contributes one structural unit
    pe_ = pc.assign(entry=pc.complex.map(entry_of)).groupby(["entry", "arm"]).agg(cases=("complex", "size"), cases_redocked=("case_success", "sum")).reset_index()
    pe_.to_csv(os.path.join(T, "S6_per_entry.csv"), index=False)
    # ---- Table 3: arm summary
    rows = []
    allp = p[p.repeat == 1]
    for arm in ARMS:
        sub = pc[pc.arm == arm]
        if sub.empty:
            continue
        sub_v = sub[sub.complex.isin(valid)]
        ent_df = sub.assign(entry=sub.complex.map(entry_of)).groupby("entry").case_success
        ent_any, ent_frac = ent_df.max(), ent_df.mean()
        r_all = sub.median_rmsd.dropna()
        pj = allp[allp.arm == arm]
        pj_can = pj[pj.variant == "canonical"]
        sd = ct_strict_arm = case_table(o, strict=True); ss = sd[(sd.arm == arm)]
        oc = o[(o.arm == arm) & (o.variant == "canonical")]
        rows.append(dict(arm=arm, cases_redocked=int(sub.case_success.sum()), n_cases=len(sub), entries_with_any_case_redocked=int(ent_any.sum()), n_entries=len(ent_any), entries_mean_case_fraction=round(float(ent_frac.sum()), 2),
                         cases_redocked_strict=int(ss.case_success.sum()),      # strict = RMSD <= 2 A AND stereo + (Meeko-graph poses) bond orders identical to the crystal ligand
                         cases_redocked_in_control_valid=int(sub_v.case_success.sum()), n_control_valid=len(sub_v),
                         median_rmsd=round(r_all.median(), 2), iqr_lo=round(r_all.quantile(.25), 2), iqr_hi=round(r_all.quantile(.75), 2),
                         mean_rmsd=round(r_all.mean(), 2), sd_rmsd=round(r_all.std(ddof=1), 2), n_rmsd=len(r_all),
                         seeds_min=int(sub.n_seeds.min()), seeds_max=int(sub.n_seeds.max()), seed_concordant_cases=int(sub.seed_concordant.sum()),
                         prep_success_all_inputs=f"{int((pj.n_states > 0).sum())}/{len(pj)}",
                         prep_success_canonical=f"{int((pj_can.n_states > 0).sum())}/{len(pj_can)}",
                         median_prep_s=round(pj_can.runtime_s.median(), 3), median_prep_s_per_state=round((pj_can.runtime_s / pj_can.n_states.clip(lower=1)).median(), 3), min_prep_s=round(pj_can.runtime_s.min(), 3), max_prep_s=round(pj_can.runtime_s.max(), 2),
                         median_states=float(pj_can.n_states.median()), max_states=int(pj_can.n_states.max()),
                         median_dock_s_per_ligand=round(pd.to_numeric(oc.dock_s_total, errors="coerce").median(), 1)))
    t3 = pd.DataFrame(rows); t3.to_csv(os.path.join(T, "T3_arm_summary.csv"), index=False)
    # ---- paired comparisons with the default ILP arm (exploratory, 9 cases)
    base = pc[pc.arm == "ILP_default"].set_index("complex")
    pr = []
    for arm in ARMS[1:]:
        s = pc[pc.arm == arm].set_index("complex")
        com = [c for c in base.index if c in s.index]
        a, b = base.loc[com, "case_success"], s.loc[com, "case_success"]
        n10, n01 = int(((a == 1) & (b == 0)).sum()), int(((a == 0) & (b == 1)).sum())
        pval = stats.binomtest(n10, n10 + n01, 0.5).pvalue if (n10 + n01) else 1.0
        dr = (s.loc[com, "median_rmsd"] - base.loc[com, "median_rmsd"]).dropna()
        w = stats.wilcoxon(dr).pvalue if (len(dr) > 5 and (dr != 0).any()) else float("nan")
        # sensitivity: (i) drop the 5X72 pair (7 independent entries); (ii) collapse 5X72 to one unit (success if any of its cases is redocked)
        ent_a = base.assign(e=base.index.map(entry_of)).groupby("e").case_success.max(); ent_b = s.assign(e=s.index.map(entry_of)).groupby("e").case_success.max()
        ce = [e for e in ent_a.index if e in ent_b.index]
        e10, e01 = int(((ent_a[ce] == 1) & (ent_b[ce] == 0)).sum()), int(((ent_a[ce] == 0) & (ent_b[ce] == 1)).sum())
        pe_p = stats.binomtest(e10, e10 + e01, 0.5).pvalue if (e10 + e01) else 1.0
        x = [c for c in com if entry_of(c) != "5X72"]; a2, b2 = base.loc[x, "case_success"], s.loc[x, "case_success"]
        x10, x01 = int(((a2 == 1) & (b2 == 0)).sum()), int(((a2 == 0) & (b2 == 1)).sum())
        x_p = stats.binomtest(x10, x10 + x01, 0.5).pvalue if (x10 + x01) else 1.0
        pr.append(dict(comparator=arm, n_cases=len(com),
                       entry_level_default_only=e10, entry_level_comparator_only=e01, entry_level_sign_p=round(pe_p, 3), n_entries=len(ce),
                       excl_5X72_default_only=x10, excl_5X72_comparator_only=x01, excl_5X72_sign_p=round(x_p, 3), n_excl_5X72=len(x), default_only_success=n10, comparator_only_success=n01, exact_sign_test_p=round(pval, 3),
                       wilcoxon_p_rmsd=round(w, 3) if w == w else "", median_rmsd_diff_comparator_minus_default=round(float(dr.median()), 2) if len(dr) else ""))
    pd.DataFrame(pr).to_csv(os.path.join(T, "S2_paired_comparisons.csv"), index=False)
    # ---- input-variant robustness (cases redocked per variant; single seed 1)
    rb = o[(o.seed == 1) & (o.arm.isin(["ILP_default", "RDKit_Meeko_naive", "OpenBabel"]))].copy()
    rb["prep_fail"] = rb.failure_reason.fillna("").str.startswith("prep_").astype(int)
    rb["vina_fail"] = rb.failure_reason.fillna("").str.startswith("vina_").astype(int)
    rbt = rb.groupby(["arm", "variant"]).agg(n=("complex", "size"), prep_failures=("prep_fail", "sum"), vina_failures=("vina_fail", "sum"),
                                              redocked=("success_rmsd", "sum"), stereo_strict=("success_strict", "sum"),
                                              median_rmsd=("rmsd_top1", lambda s: round(pd.to_numeric(s, errors="coerce").median(), 2))).reset_index()
    rbt.to_csv(os.path.join(T, "T5_input_variant_robustness.csv"), index=False)
    # ---- reproducibility: repeat prep identical; canonical vs randomised
    rep = []
    for arm in ARMS:
        a = p[(p.arm == arm) & (p.variant == "canonical")]
        r1, r2 = a[a.repeat == 1].set_index("complex"), a[a.repeat == 2].set_index("complex")
        same = sum(1 for c in r1.index if c in r2.index and str(r1.loc[c, "state_hashes"]) == str(r2.loc[c, "state_hashes"]))
        rnd = p[(p.arm == arm) & (p.variant == "randomised_order") & (p.repeat == 1)].set_index("complex")
        same_r = sum(1 for c in r1.index if c in rnd.index and set(str(r1.loc[c, "state_hashes"]).split("|")) == set(str(rnd.loc[c, "state_hashes"]).split("|")))
        rep.append(dict(arm=arm, identical_on_repeat=f"{same}/{len(r1)}", identical_canonical_vs_randomised_smiles=f"{same_r}/{len(r1)}"))
    pd.DataFrame(rep).to_csv(os.path.join(T, "T6_reproducibility.csv"), index=False)
    # ---- efficiency per ligand (canonical)
    pe = p[(p.variant == "canonical") & (p.repeat == 1) & (p.arm.isin(ARMS))][["complex", "arm", "runtime_s", "n_states"]]
    dock_tot = o[(o.variant == "canonical") & (o.seed == 1) & (o.arm.isin(ARMS))][["complex", "arm", "dock_s_total"]]
    ef = pe.merge(dock_tot, on=["complex", "arm"], how="left"); ef["dock_s_total"] = pd.to_numeric(ef.dock_s_total, errors="coerce")
    ef["total_s"] = ef.runtime_s + ef.dock_s_total; ef.to_csv(os.path.join(T, "T7_efficiency_per_ligand.csv"), index=False)
    # ---- failure inventory (nothing excluded silently)
    fail = o[o.failure_reason.fillna("") != ""][["complex", "variant", "arm", "seed", "failure_reason", "rmsd_top1"]]
    fail.to_csv(os.path.join(T, "S3_failures_and_non_successes.csv"), index=False)
    # ---- enumeration analysis: does the state set contain a good state, and does the score select it?
    en = o[(o.variant == "canonical") & (o.seed == 1) & (o.arm.str.startswith("ILP_") | (o.arm == "GypsumDL_Meeko"))].copy()
    en["selected"] = pd.to_numeric(en.rmsd_top1, errors="coerce"); en["best_state"] = pd.to_numeric(en.best_state_rmsd, errors="coerce")
    en[["complex", "arm", "n_states", "selected", "best_state", "stereo_mismatch", "success_rmsd"]].to_csv(os.path.join(T, "T8_enumeration_analysis.csv"), index=False)
    # ---- Table 1: dataset
    t1 = []
    for f in sorted(glob.glob(os.path.join(HERE, "data", "rcsb", "*", "info.json"))):
        i = json.load(open(f)); m = i["entry_metadata"]
        t1.append(dict(complex=i["complex_id"], pdb=i["pdb_id"], resolution_A=i["resolution"], ligand=i["ligand"], heavy_atoms=i["heavy_atoms"],
                       ligand_altloc=("A (occ %.2f)" % i["ligand_mean_occupancy"]) if i["ligand_altlocs"] not in ("\x00", "") else "none",
                       receptor_chains="+".join(i["receptor_chains"]), receptor_atoms_rebuilt=i["missing_heavy_atoms_rebuilt"], internal_gaps_not_built=i["internal_gaps_not_built"],
                       residues_dropped=len(i["residues_dropped"]), box_A=i["box"], covalent=m["covalent_links_to_ligand"], r_free=m["r_free"],
                       engineered_or_conflict_residues=len(m["seq_differences"])))
    pd.DataFrame(t1).to_csv(os.path.join(T, "T1_dataset.csv"), index=False)
    json.dump(S, open(os.path.join(RES, "summary.json"), "w"), indent=1)
    print(t3.to_string()); print(S)


if __name__ == "__main__":
    main()
