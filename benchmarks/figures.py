#!/usr/bin/env python3
"""Figures 1-6 for the manuscript, generated only from benchmarks/results/*.csv and data/rcsb (no manual assembly)."""
import json, os, sys, glob
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from rdkit import Chem, RDLogger
from rdkit.Chem import Draw
RDLogger.DisableLog("rdApp.*")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import rmsd
RES = os.path.join(HERE, "results"); FIG = os.path.join(RES, "figures"); os.makedirs(FIG, exist_ok=True)
ARMS = ["ILP_default", "ILP_protomer", "ILP_tautomer", "ILP_stereo", "ILP_combined", "RDKit_Meeko_naive", "GypsumDL_Meeko", "OpenBabel"]
LABEL = {"ILP_default": "ILP\ndefault", "ILP_protomer": "ILP\nprotomer", "ILP_tautomer": "ILP\ntautomer", "ILP_stereo": "ILP\nstereo", "ILP_combined": "ILP\ncombined",
         "RDKit_Meeko_naive": "RDKit+\nMeeko", "GypsumDL_Meeko": "Gypsum-DL\n+Meeko", "OpenBabel": "Open\nBabel", "Crystal_control": "Crystal\ncontrol"}
FAM = {"ILP": "#257de0", "RDKit": "#f47230", "Gypsum": "#6a4ce2", "OpenBabel": "#008a17", "Crystal": "#767676"}
def colour(a): return FAM["ILP"] if a.startswith("ILP") else FAM["RDKit"] if a.startswith("RDKit") else FAM["Gypsum"] if a.startswith("Gypsum") else FAM["OpenBabel"] if a == "OpenBabel" else FAM["Crystal"]
INK, GRID = "#191919", "#e3e3e3"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": "#999999", "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 100, "savefig.dpi": 300, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6})
CTRL_FAILED = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "summary.json")))["control_failed_cases"]
CASES = ["1UW6_NCT", "5X72_P59", "5X72_P69", "3MXF_JQ1", "1M17_AQ4", "2HYY_STI", "6O0K_LBM", "5LOF_70R", "4LVT_1XJ"]   # by ligand size
CASE_LABEL = lambda c: c.replace("_", " ")


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def fig1():
    info = {c: json.load(open(os.path.join(HERE, "data", "rcsb", c, "info.json"))) for c in CASES}
    man = pd.read_csv(os.path.join(HERE, "benchmark_manifest.csv")).set_index("complex_id")
    fig, axs = plt.subplots(3, 3, figsize=(7.2, 7.6))
    for ax, c in zip(axs.ravel(), CASES):
        m = Chem.RemoveHs(Chem.MolFromMolFile(os.path.join(HERE, "data", "rcsb", c, "reference_ligand.sdf"), removeHs=False))
        Chem.AssignStereochemistryFrom3D(m)
        from rdkit.Chem import AllChem
        m2 = Chem.Mol(m); m2.RemoveAllConformers(); AllChem.Compute2DCoords(m2)
        dr = Draw.rdMolDraw2D.MolDraw2DCairo(560, 420); dr.drawOptions().addStereoAnnotation = False; dr.drawOptions().bondLineWidth = 2
        dr.DrawMolecule(m2); dr.FinishDrawing()
        import io; from PIL import Image
        img = Image.open(io.BytesIO(dr.GetDrawingText()))
        ax.imshow(img); ax.axis("off"); ax.grid(False)
        r = man.loc[c]
        ax.set_title(f"{c.split('_')[0]} · {r['ligand_code']} · {r['resolution_A']:.2f} Å", fontsize=9, color=INK, loc="left")
        import textwrap
        cap = "\n".join(textwrap.wrap(f"{r['target']}; {r['target_family']}", 30)) + f"\n{r['ligand_heavy_atoms_in_entry']} heavy atoms"
        ax.text(0.0, -0.02, cap, transform=ax.transAxes, fontsize=7, va="top", color="#4d4d4d")
    fig.subplots_adjust(hspace=0.55, wspace=0.12)
    save(fig, "Fig1_benchmark_dataset")


def case_medians(o, arm_list):
    d = o[(o.variant == "canonical") | (o.arm == "Crystal_control")].copy(); d["r"] = pd.to_numeric(d.rmsd_top1, errors="coerce")
    return d[d.arm.isin(arm_list)].groupby(["arm", "complex"]).agg(med=("r", "median"), lo=("r", "min"), hi=("r", "max"), n=("r", "size"), nfail=("failure_reason", lambda s: int(s.fillna("").str.startswith(("prep_", "vina_", "pose_")).sum()))).reset_index()


def fig2(o):
    arms = ["Crystal_control"] + ARMS
    cm = case_medians(o, arms); fig, ax = plt.subplots(figsize=(7.2, 4.2))
    rng = np.random.default_rng(0)
    for i, a in enumerate(arms):
        s = cm[cm.arm == a].dropna(subset=["med"])
        if s.empty: continue
        v = s.med.values; q1, q2, q3 = np.percentile(v, [25, 50, 75])
        ax.add_patch(plt.Rectangle((i - 0.27, q1), 0.54, q3 - q1, fc=colour(a), alpha=0.16, ec=colour(a), lw=0.8))
        ax.plot([i - 0.27, i + 0.27], [q2, q2], color=colour(a), lw=1.8)
        x = i + rng.uniform(-0.17, 0.17, len(s))
        for xi, (_, r) in zip(x, s.iterrows()):
            if r.n > 1: ax.plot([xi, xi], [r.lo, r.hi], color=colour(a), lw=0.8, alpha=0.55)
        cinv = s.complex.isin(CTRL_FAILED).values                       # hollow markers = cases whose crystal-ligand control failed (protocol-limited)
        ax.scatter(x[~cinv], v[~cinv], s=22, color=colour(a), edgecolor="white", linewidth=0.8, zorder=3)
        ax.scatter(x[cinv], v[cinv], s=26, facecolor="white", edgecolor=colour(a), linewidth=1.2, zorder=3)
        ns = sorted(s.n.unique()); ax.text(i, -0.115, "seeds: " + "/".join(str(int(k)) for k in ns), ha="center", va="top", fontsize=6, color="#4d4d4d", transform=ax.get_xaxis_transform())
        nf = int(cm[(cm.arm == a)].nfail.sum()); nfa = len(CASES) - len(s)
        if nfa: ax.text(i, 1.02, f"{nfa} not\nprepared", ha="center", va="bottom", fontsize=6.5, color=INK, transform=ax.get_xaxis_transform())
    ax.axhline(2.0, color="#191919", ls="--", lw=0.9); ax.text(len(arms) - 0.45, 2.1, "2 Å (descriptive guide)", ha="right", va="bottom", fontsize=7, color="#4d4d4d")
    ax.set_xticks(range(len(arms))); ax.set_xticklabels([LABEL[a] for a in arms], fontsize=7.5); ax.set_ylabel("Top-1 heavy-atom RMSD to crystal ligand (Å)")
    ax.set_yscale("symlog", linthresh=2, linscale=1.2); ax.set_yticks([0, 0.5, 1, 2, 4, 8, 16]); ax.set_yticklabels(["0", "0.5", "1", "2", "4", "8", "16"]); ax.set_ylim(0, 22); ax.grid(axis="x", visible=False)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color="#555555", label="ligand case, control-valid (median of Vina seeds; bar = seed range)"),
                       Line2D([], [], marker="o", ls="", mfc="white", mec="#555555", label="ligand case, crystal control failed (1M17, 5LOF)")], loc="upper left", frameon=False, fontsize=7, bbox_to_anchor=(0.0, 1.22))
    save(fig, "Fig2_redocking_rmsd")


def pose_xy(ref, pose, rec_xyz, centre):
    X = ref.GetConformer().GetPositions(); c = X.mean(0); u, s, vt = np.linalg.svd(X - c); P = vt[:2]
    f = lambda A: (np.asarray(A) - c) @ P.T
    return f, X


def fig3(o):
    d = o[(o.variant == "canonical") & (o.arm == "ILP_default") & (o.seed == 1)].copy(); d["r"] = pd.to_numeric(d.rmsd_top1, errors="coerce")
    valid = json.load(open(os.path.join(RES, "summary.json")))["control_valid_cases"]     # only cases whose crystal control reproduces the pose
    d = d[d.complex.isin(valid)].dropna(subset=["r"]).sort_values("r")
    ok = d[d.r <= 2]; bad = d[d.r > 2]
    pick = []
    if len(ok): pick += [ok.iloc[0].complex, ok.iloc[len(ok) // 2].complex]
    if len(ok) > 2: pick.append(ok.iloc[-1].complex)
    if len(bad): pick.append(bad.iloc[-1].complex)
    pick = list(dict.fromkeys(pick))[:4]
    fig, axs = plt.subplots(1, len(pick), figsize=(1.9 * len(pick) + 0.4, 2.6)); axs = np.atleast_1d(axs)
    man = pd.read_csv(os.path.join(HERE, "manifest_rcsb.csv")).set_index("complex_id")
    for ax, c in zip(axs, pick):
        r = d[d.complex == c].iloc[0]
        ref = Chem.RemoveHs(Chem.MolFromMolFile(os.path.join(HERE, man.loc[c, "reference_ligand"]), removeHs=False))
        text = open(os.path.join(RES, "pdbqt", c, f"{r.selected_hash}_s1_out.pdbqt")).read()
        pm = rmsd.pose_heavy_mols(text)[0][1]
        f, X = pose_xy(ref, pm, None, None)
        rx = f(X); px = f(pm.GetConformer().GetPositions())
        # receptor atoms within 4.5 A of the crystal ligand
        rec = [l for l in open(os.path.join(HERE, "data", "rcsb", c, "receptor_H.pdb")) if l.startswith(("ATOM", "HETATM")) and l[76:78].strip() != "H"]
        R = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in rec])
        near = R[(np.linalg.norm(R[:, None] - X[None], axis=2).min(1) < 4.5)]
        if len(near): q = f(near); ax.scatter(q[:, 0], q[:, 1], s=6, color="#c4c4c4", zorder=1, linewidth=0)
        for b in ref.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx(); ax.plot(*zip(rx[i], rx[j]), color="#191919", lw=2.0, zorder=2, solid_capstyle="round")
        for b in pm.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx(); ax.plot(*zip(px[i], px[j]), color="#f47230", lw=1.3, zorder=3, solid_capstyle="round")
        ax.set_aspect("equal"); ax.axis("off"); ax.grid(False)
        ax.set_title(f"{CASE_LABEL(c)}\nRMSD {r.r:.2f} Å" + ("" if r.r <= 2 else " (not redocked)"), fontsize=8, color=INK)
    axs[0].legend(handles=[Line2D([], [], color="#191919", lw=2, label="crystal ligand"), Line2D([], [], color="#f47230", lw=1.3, label="ILP default, redocked top-1 (seed 1)"),
                           Line2D([], [], marker="o", ls="", color="#c4c4c4", ms=3, label="receptor atoms ≤4.5 Å")], loc="upper center", bbox_to_anchor=(1.8, 0.02), ncol=3, frameon=False, fontsize=7)
    save(fig, "Fig3_superpositions")


def fig4(o, p, q):
    arms = ARMS; cols = ["Prepared", "Atoms and\ngraph match", "Bond orders\nmatch", "Stereo\nreproduced", "No gross\nclash", "PDBQT syntax\nvalid", "Vina\ncompleted", "Redocked\n≤2 Å"]
    Q = q[q.variant == "canonical"]; A = np.full((len(arms), len(cols)), np.nan); T = [[""] * len(cols) for _ in arms]
    for i, a in enumerate(arms):
        qa = Q[Q.arm == a]; n = len(CASES)
        def cov(f, need=any):  # number of cases satisfying f in at least one state / all states
            return sum(1 for c in CASES if len(qa[qa.complex == c]) and need(f(r) for _, r in qa[qa.complex == c].iterrows()))
        vals = []
        prep_ok = sum(1 for c in CASES if len(qa[(qa.complex == c) & (qa.prep_ok == 1)])); vals.append((prep_ok, n))
        vals.append((cov(lambda r: r.composition_ok is True or r.composition_ok == "True") if False else sum(1 for c in CASES if ((qa.complex == c) & (qa.graph_ok.astype(str) == "True")).any()), n))
        bo = qa[qa.bond_diffs.notna()]
        vals.append((sum(1 for c in CASES if ((bo.complex == c) & (bo.bond_diffs == 0)).any()), n) if len(bo) else None)
        st = qa[qa.stereo_ok.astype(str).isin(["True", "False"])]; stc = [c for c in CASES if (qa[(qa.complex == c)].stereo_checked.fillna(0).astype(float) > 0).any()]
        vals.append((sum(1 for c in stc if ((st.complex == c) & (st.stereo_ok.astype(str) == "True")).any()), len(stc)))
        cl = qa[qa.clash_min_A.notna()]
        vals.append((sum(1 for c in CASES if len(cl[cl.complex == c]) and (cl[cl.complex == c].clash_min_A.astype(float) >= 1.5).all()), n))
        vals.append((sum(1 for c in CASES if len(qa[qa.complex == c]) and all(str(r.parsed) == "True" and str(r.atom_types_ok) == "True" and str(r.torsion_tree_ok) == "True" for _, r in qa[qa.complex == c].iterrows())), n))
        oa = o[(o.arm == a) & (o.variant == "canonical") & (o.seed == 1)]
        vals.append((int((~oa.failure_reason.fillna("").str.startswith(("prep_", "vina_"))).sum()), n))
        vals.append((int(oa.success_rmsd.sum()), n))
        for j, v in enumerate(vals):
            if v is None or v[1] == 0: T[i][j] = "n.a."; continue
            A[i, j] = v[0] / v[1]; T[i][j] = f"{v[0]}/{v[1]}"
    fig, ax = plt.subplots(figsize=(7.2, 3.6)); ax.grid(False)
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("b", ["#f4f8fd", "#257de0"]); M = np.ma.masked_invalid(A)
    ax.imshow(M, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i in range(len(arms)):
        for j in range(len(cols)):
            if np.isnan(A[i, j]):
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fc="#ececec", ec="white", hatch="///", lw=0)); ax.text(j, i, "not\nassessed", ha="center", va="center", fontsize=6.5, color="#4d4d4d")
            else:
                ax.text(j, i, T[i][j], ha="center", va="center", fontsize=8, color="white" if A[i, j] > 0.6 else INK)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, fontsize=7); ax.set_yticks(range(len(arms))); ax.set_yticklabels([LABEL[a].replace("\n", " ") for a in arms], fontsize=8)
    ax.xaxis.tick_top(); [s.set_visible(False) for s in ax.spines.values()]
    ax.set_xticks(np.arange(-.5, len(cols)), minor=True); ax.set_yticks(np.arange(-.5, len(arms)), minor=True); ax.grid(which="minor", color="white", lw=1.5); ax.tick_params(which="both", length=0)
    save(fig, "Fig4_structural_QC_and_performance")


def fig5(p, o):
    e = pd.read_csv(os.path.join(RES, "tables", "T7_efficiency_per_ligand.csv"))
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 3.2)); rng = np.random.default_rng(1)
    spec = [("runtime_s", "Preparation time per ligand (s)", True), ("n_states", "Prepared states per ligand", False), ("total_s", "Preparation + docking of all states,\nseed 1 (s)", True)]
    for ax, (col, lab, lg) in zip(axs, spec):
        for i, a in enumerate(ARMS):
            s = e[e.arm == a].dropna(subset=[col]); x = i + rng.uniform(-.18, .18, len(s))
            ax.scatter(x, s[col], s=14, color=colour(a), edgecolor="white", linewidth=.6, zorder=3)
            if len(s): ax.plot([i - .3, i + .3], [s[col].median()] * 2, color=INK, lw=1.4)
        if lg: ax.set_yscale("log")
        ax.set_xticks(range(len(ARMS))); ax.set_xticklabels([LABEL[a].replace("\n", " ") for a in ARMS], rotation=60, ha="right", fontsize=6.8); ax.set_ylabel(lab, fontsize=8); ax.grid(axis="x", visible=False)
    axs[0].legend(handles=[Line2D([], [], color=INK, lw=1.4, label="median"), Line2D([], [], marker="o", ls="", color="#555555", ms=4, label="one ligand case")], frameon=False, fontsize=7, loc="upper left")
    fig.tight_layout(); save(fig, "Fig5_computational_efficiency")


def fig6(o):
    d = pd.read_csv(os.path.join(RES, "tables", "T8_enumeration_analysis.csv")); arms = [a for a in ARMS if a not in ("RDKit_Meeko_naive", "OpenBabel")]
    fig, ax = plt.subplots(figsize=(4.6, 4.4))
    lim = 20; ax.plot([0.2, lim], [0.2, lim], color="#999999", lw=0.8); ax.axhline(2, color=INK, ls="--", lw=.7); ax.axvline(2, color=INK, ls="--", lw=.7)
    mk = {"ILP_default": "o", "ILP_protomer": "s", "ILP_tautomer": "^", "ILP_stereo": "D", "ILP_combined": "P", "GypsumDL_Meeko": "X"}
    for a in arms:
        s = d[d.arm == a].dropna(subset=["selected", "best_state"])
        ax.scatter(s.best_state, s.selected, marker=mk[a], s=26 + 6 * s.n_states, color=colour(a), edgecolor="white", linewidth=.7, alpha=.9, label=LABEL[a].replace("\n", " "), zorder=3)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.2, lim); ax.set_ylim(0.2, lim)
    ax.set_xlabel("Best RMSD among the arm's states (Å)\n(what an ideal state selector could reach)"); ax.set_ylabel("RMSD of the best-Vina-score state (Å)")
    ax.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3, title="marker size grows with the number of states", title_fontsize=7)
    save(fig, "Fig6_state_enumeration")


def main():
    o = pd.read_csv(os.path.join(RES, "outcomes.csv")); p = pd.read_csv(os.path.join(RES, "prep.csv")); q = pd.read_csv(os.path.join(RES, "prepqc.csv"))
    for f in (fig1, ):
        f()
    fig2(o); fig3(o); fig4(o, p, q); fig5(p, o); fig6(o)
    print("figures written to", FIG)


if __name__ == "__main__":
    main()
