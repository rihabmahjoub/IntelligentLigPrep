# Diagnostics for 1M17_AQ4

## D3  state sent to Vina by each route (REMARK SMILES in the PDBQT)

* **crystal_control**: `C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1`  formal charge 0
* **ILP_default**: `C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1`  formal charge 0
* **RDKit_Meeko_naive**: `C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1`  formal charge 0

Input SMILES of the benchmark: `C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1`

If the ILP default state differs from the crystal-control/neutral state in charge, compare their redocking below: a difference that follows the charge state points at protonation (Vina has no explicit electrostatics; donor/acceptor typing changes), not at the docking box or receptor.

## D4  receptor environment of the crystal pose

* closest ligand-receptor atom distance in the prepared receptor: 1.51 A (< 2.2 A would indicate a steric clash of the prepared receptor with the crystal pose)
* receptor atoms within 4.5 A of the ligand: 66;  receptor chains used: ['A'];  atoms rebuilt: 0;  internal gaps not built: 3
* contact atoms from other chains/symmetry mates excluded from the receptor (see info.json, `contacts_excluded*`): {'other_chain_contacts_excluded_atoms_4p5A': {}, 'symmetry_mate_contacts_excluded_atoms_4p5A': 0}

## D1  scoring vs search (Vina scores in kcal/mol; lower = better)

| ligand | input_pose_score | local_min_score |
|---|---|---|
| crystal_control | -5.827 | -6.574 |

`input_pose_score` = Vina score of the crystal pose as deposited (after hydrogen placement); `local_min_score` = after local minimisation. Compare with `median_top1_score` of the crystal_control rows in D2: a docked decoy scoring clearly better than the minimised crystal pose means the scoring function (or receptor preparation) prefers the decoy.

## D2  search settings (each row: N seeds)

| ligand | box | exhaustiveness | n | median_top1_rmsd | min_top1_rmsd | n_top1_le_2A | median_best_of_9 | median_top1_score |
|---|---|---|---|---|---|---|---|---|
| ILP_default | 26.0 | 8 | 5 | 1.43 | 1.36 | 3 | 1.36 | -7.248 |
| ILP_default | 26.0 | 32 | 5 | 1.4 | 1.31 | 4 | 1.4 | -7.39 |
| ILP_default | 36.0 | 8 | 5 | 1.45 | 1.41 | 3 | 1.41 | -7.268 |
| ILP_default | 36.0 | 32 | 5 | 1.45 | 1.34 | 3 | 1.37 | -7.344 |
| RDKit_Meeko_naive | 26.0 | 8 | 5 | 1.43 | 1.36 | 3 | 1.36 | -7.248 |
| RDKit_Meeko_naive | 26.0 | 32 | 5 | 1.4 | 1.31 | 4 | 1.4 | -7.39 |
| RDKit_Meeko_naive | 36.0 | 8 | 5 | 1.45 | 1.41 | 3 | 1.41 | -7.268 |
| RDKit_Meeko_naive | 36.0 | 32 | 5 | 1.45 | 1.34 | 3 | 1.37 | -7.344 |
| crystal_control | 26.0 | 8 | 5 | 5.95 | 5.76 | 0 | 1.48 | -6.991 |
| crystal_control | 26.0 | 32 | 5 | 5.93 | 1.23 | 2 | 1.52 | -7.066 |
| crystal_control | 36.0 | 8 | 5 | 5.91 | 1.72 | 1 | 1.54 | -7.093 |
| crystal_control | 36.0 | 32 | 5 | 5.94 | 5.92 | 0 | 1.46 | -7.032 |

Reading: if raising exhaustiveness/box rescues the crystal control, the benchmark protocol (exhaustiveness 8) was too weak for this ligand; if the control still fails while `median_top1_score` is *better* than the crystal-pose score in D1, the scoring function prefers a decoy.

