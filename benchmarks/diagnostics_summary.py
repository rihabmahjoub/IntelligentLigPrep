#!/usr/bin/env python3
"""Supplementary Table S7 and Figure S7 from the real diagnostic runs in diagnostics/<case>/ (made by diagnose_case.py).
Reads only D1_crystal_pose_scores.csv, D2_search_grid.csv (per-seed rows) and report.md (D3/D4). No data are generated here.
Writes diagnostics/S7_diagnostics.csv, diagnostics/S7_search_grid_summary.csv, diagnostics/FigS7_search_sensitivity.png/.pdf."""
import re, sys
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = Path(__file__).resolve().parent / "diagnostics"
CASES = ["5LOF_70R", "1M17_AQ4"]
ROUTES = ["crystal_control", "ILP_default", "RDKit_Meeko_naive"]
LAB = {"crystal_control": "Crystal control", "ILP_default": "IntelligentLigPrep default", "RDKit_Meeko_naive": "RDKit + Meeko (naive)"}


def parse_report(path):
    t = Path(path).read_text()
    charges = dict(re.findall(r"\* \*\*(\w+)\*\*: `[^`]*`\s+formal charge (-?\d+)", t))
    m = re.search(r"closest ligand-receptor atom distance[^:]*: ([\d.]+) A", t)
    n = re.search(r"receptor atoms within 4\.5 A of the ligand: (\d+);.*?atoms rebuilt: (\d+);\s+internal gaps not built: (\d+)", t)
    return charges, float(m.group(1)), int(n.group(1)), int(n.group(2)), int(n.group(3))


rows, grid = [], []
for c in CASES:
    ch, dmin, n45, reb, gaps = parse_report(D / c / "report.md")
    d1 = pd.read_csv(D / c / "D1_crystal_pose_scores.csv").iloc[0]
    d2 = pd.read_csv(D / c / "D2_search_grid.csv")
    g = (d2.groupby(["ligand", "box", "exhaustiveness"])
           .agg(n=("seed", "count"), median_top1_rmsd=("top1_rmsd", "median"), min_top1_rmsd=("top1_rmsd", "min"),
                n_top1_le_2A=("top1_rmsd", lambda s: int((s <= 2.0).sum())), median_best_of_9=("best_of_9_rmsd", "median"),
                median_top1_score=("top1_score", "median")).reset_index())
    g.insert(0, "case", c)
    grid.append(g)
    rows.append({"case": c, "formal_charge_crystal_control": ch.get("crystal_control"), "formal_charge_ILP_default": ch.get("ILP_default"),
                 "formal_charge_naive": ch.get("RDKit_Meeko_naive"), "vina_score_crystal_pose": d1.input_pose_score,
                 "vina_score_crystal_pose_local_min": d1.local_min_score, "min_ligand_receptor_distance_A": dmin,
                 "receptor_atoms_within_4.5A": n45, "atoms_rebuilt": reb, "internal_gaps": gaps})
pd.DataFrame(rows).to_csv(D / "S7_diagnostics.csv", index=False)
G = pd.concat(grid); G.round(3).to_csv(D / "S7_search_grid_summary.csv", index=False)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
col = {"crystal_control": "#555555", "ILP_default": "#1B4EB8", "RDKit_Meeko_naive": "#B45309"}
mk = {"crystal_control": "s", "ILP_default": "o", "RDKit_Meeko_naive": "^"}
for ax, c in zip(axes, CASES):
    d2 = pd.read_csv(D / c / "D2_search_grid.csv")
    cfgs = sorted(set(zip(d2.box, d2.exhaustiveness)))
    for k, (b, e) in enumerate(cfgs):
        for r, lig in enumerate(ROUTES):
            s = d2[(d2.ligand == lig) & (d2.box == b) & (d2.exhaustiveness == e)]
            if s.empty: continue
            x = k + (r - 1) * 0.26
            ax.scatter([x] * len(s), s.top1_rmsd, color=col[lig], marker=mk[lig], s=26, zorder=3, label=f"{LAB[lig]}, top-1" if k == 0 else None)
            ax.scatter([x + 0.07] * len(s), s.best_of_9_rmsd, facecolors="none", edgecolors=col[lig], marker=mk[lig], s=26, zorder=3,
                       label="best of 9 poses (hollow)" if (k == 0 and r == 0) else None)
            ax.hlines(s.top1_rmsd.median(), x - 0.1, x + 0.1, color=col[lig], lw=2, zorder=4)
    ax.axhline(2.0, ls="--", color="black", lw=1)
    ax.set_xticks(range(len(cfgs))); ax.set_xticklabels([f"box {int(b)} Å\nexh. {e}" for b, e in cfgs], fontsize=8)
    ax.set_title(c.replace("_", " – "), fontsize=10); ax.grid(axis="y", alpha=.25)
axes[0].set_ylabel("Heavy-atom RMSD to crystal ligand (Å)")
h, l = axes[0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=4, fontsize=8, frameon=False)
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(D / "FigS7_search_sensitivity.png", dpi=200); fig.savefig(D / "FigS7_search_sensitivity.pdf")
print(pd.DataFrame(rows).T); print(G.round(2).to_string())
