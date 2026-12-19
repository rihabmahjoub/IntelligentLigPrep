# Investigating the 5LOF and 1M17 crystal-control failures

Run from `benchmarks/` on a machine with Vina (needs the existing `results/` and `data/`; nothing in `results/` is modified):

    PDBFIXER_PATH not needed
    python diagnose_case.py 5LOF_70R --seeds 5 --workers 2 --out diagnostics/5LOF_70R
    python diagnose_case.py 1M17_AQ4 --seeds 5 --workers 2 --out diagnostics/1M17_AQ4
    (quick version without the search grid: add --skip-search-grid)

Outputs: `report.md`, `D1_crystal_pose_scores.csv`, `D2_search_grid.csv`. Runtime for 5LOF: roughly 12 combinations x 5 seeds x 3 ligands; expect hours on 2 cores (exhaustiveness 32 and box+10 A are the slow ones).

How to read it
* D1/D2 scoring vs search: if the minimised crystal pose scores clearly worse than the docked decoy (D2 `median_top1_score`), Vina prefers the decoy: scoring/receptor problem, not search. If the crystal pose scores better than anything found, raise exhaustiveness/box until the control succeeds.
* D3 protonation: compare ILP_default (anion for 5LOF) with the neutral acid (naive/control) in D2. If the neutral state redocks and the anion does not (same box/exhaustiveness/seeds), the failure follows the protonation state.
* D4 receptor: a closest ligand-receptor distance < 2.2 A means the prepared receptor clashes with the crystal pose (receptor preparation problem); check that excluded contacts are zero or understood.
Further manual checks for 5LOF: Arg263 side-chain conformation in the prepared receptor; whether the MBP linker region (residues 173-) truncated part of the pocket; for 1M17 the 3 internal gaps near the pocket.
If you change the benchmark protocol (exhaustiveness, box, receptor) the whole benchmark must be re-docked; do not mix.
