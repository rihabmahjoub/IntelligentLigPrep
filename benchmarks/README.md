# Redocking benchmark (real RCSB crystal complexes only)

**Dataset.** 8 PDB entries / 9 ligand cases (1UW6 NCT, 5X72 P59 and P69, 3MXF JQ1, 1M17 AQ4, 2HYY STI, 6O0K LBM, 5LOF 70R, 4LVT 1XJ).
The two 5X72 cases share one entry and one receptor, so they are not independent; ligand cases and PDB entries are reported separately.
CIFs are in `data/rcsb_cif/` (as downloaded from RCSB). `rcsb_entries.csv` defines ligand instance, receptor chains and residue range;
`benchmark_manifest.csv` records resulting metadata (resolution, R-free, construct differences, rebuilt atoms, gaps, box).

**Pipeline (each step is a script, all resumable / deterministic):**
```
PDBFIXER_PATH=<dir> PYTHONPATH=<dir> python prepare_from_pdb.py   # references, receptors, boxes (seeded PDBFixer)
python make_manifest.py
python audit_mapping.py                                          # 47 positive/negative controls of the RMSD/atom-mapping checker
python run_benchmark.py prep ; python run_benchmark.py plan ; python run_benchmark.py dock --workers 2
python determinism_check.py
python diagnose_case.py 5LOF_70R --seeds 5 --workers 2     # optional: why does a case fail? (does NOT write to results/)
python analyze_poses.py ; python prepqc.py ; python analyze.py ; python figures.py
```
Arms: ILP_default / protomer / tautomer / stereo / combined, RDKit_Meeko_naive, GypsumDL_Meeko, OpenBabel, Crystal_control (positive control).
Vina 1.2.5, exhaustiveness 8, 9 modes, one CPU per job, cube box centred on the crystal ligand. Success = top-1 symmetry-aware heavy-atom RMSD <= 2 A, no superposition. The atom mapping is chosen jointly: the lowest-RMSD automorphism that also preserves all stereo elements and (Meeko-graph poses only; Open Babel poses have inferred connectivity, bond orders not verifiable) all bond orders. `success_strict` additionally requires those constraints.
Identical PDBQT files are docked once per seed and shared between arms (SHA-256 of the file; Vina determinism verified in `results/determinism_check.csv`).

**Seeds (compute-limited, stated in every table via `n_seeds`).** ILP_default, RDKit_Meeko_naive, OpenBabel, Crystal_control: 3 seeds on the six small/medium ligands;
enumeration arms and Gypsum-DL: seed 1. For the three largest ligands (6O0K, 5LOF, 4LVT; 5-8 min per run) only ILP_default and Crystal_control have 3 seeds.
Seeds are technical replicates, not independent samples; no confidence intervals assuming independence are reported.

**Control validity.** Declared before analysis: a case is control-valid if the crystal-ligand control redocks <= 2 A in the majority of seeds.
1M17 and 5LOF fail (protocol-limited; cause not investigated). All results are reported on 9 cases and on the 7 control-valid cases.

**Outputs.** `results/tables/` (T1 dataset, T2 methods, T3 arm summary, T4 crystal control, T5 robustness, T6 reproducibility, T7 efficiency, T8 enumeration, S1-S3), `results/figures/` Fig1-Fig6,
`results/logs/`.
Environment: `results/ENVIRONMENT.txt`. Integrity: `results/INPUTS.sha256` (receptor/ligand inputs), `results/MANIFEST.sha256` (raw outputs; checked by `audit/audit.py`).

**Limits.** Vina only; rigid receptor; PDBFixer hydrogens (no pKa-aware protonation or histidine optimisation); internal gaps not modelled; OXT removed; 2HYY Arg239 dropped (Meeko cannot parse; 13.5 A from the ligand);
reference JQ1 is the neutral form (the wwPDB component is the cation); 1UW6 receptor = chains A+B (nicotine contacts chain B); 5LOF receptor = MCL1 domain only (residues 173-321);
To add complexes: add a row to `rcsb_entries.csv` and the CIF, then rerun the pipeline.
