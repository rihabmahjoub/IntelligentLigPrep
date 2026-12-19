# Diagnostics for 5LOF_70R

## D3  state sent to Vina by each route (REMARK SMILES in the PDBQT)

* **crystal_control**: `Cc1c(-c2c(-c3ccc(F)o3)sc3ncnc(O[C@H](Cc4ccccc4OCc4ccnn4CC(F)(F)F)C(=O)O)c23)ccc(OCCN2CCN(C)CC2)c1Cl`  formal charge 0
* **ILP_default**: `Cc1c(-c2c(-c3ccc(F)o3)sc3ncnc(O[C@H](Cc4ccccc4OCc4ccnn4CC(F)(F)F)C(=O)[O-])c23)ccc(OCCN2CCN(C)CC2)c1Cl`  formal charge -1
* **RDKit_Meeko_naive**: `Cc1c(-c2c(-c3ccc(F)o3)sc3ncnc(O[C@H](Cc4ccccc4OCc4ccnn4CC(F)(F)F)C(=O)O)c23)ccc(OCCN2CCN(C)CC2)c1Cl`  formal charge 0

Input SMILES of the benchmark: `Cc1c(-c2c(-c3ccc(F)o3)sc3ncnc(O[C@H](Cc4ccccc4OCc4ccnn4CC(F)(F)F)C(=O)O)c23)ccc(OCCN2CCN(C)CC2)c1Cl`

If the ILP default state differs from the crystal-control/neutral state in charge, compare their redocking below: a difference that follows the charge state points at protonation (Vina has no explicit electrostatics; donor/acceptor typing changes), not at the docking box or receptor.

## D4  receptor environment of the crystal pose

* closest ligand-receptor atom distance in the prepared receptor: 1.74 A (< 2.2 A would indicate a steric clash of the prepared receptor with the crystal pose)
* receptor atoms within 4.5 A of the ligand: 89;  receptor chains used: ['A'];  atoms rebuilt: 19;  internal gaps not built: 1
* contact atoms from other chains/symmetry mates excluded from the receptor (see info.json, `contacts_excluded*`): {'other_chain_contacts_excluded_atoms_4p5A': {}, 'symmetry_mate_contacts_excluded_atoms_4p5A': 0}

## D1  scoring vs search (Vina scores in kcal/mol; lower = better)

| ligand | input_pose_score | local_min_score |
|---|---|---|
| crystal_control | -8.281 | -8.697 |

`input_pose_score` = Vina score of the crystal pose as deposited (after hydrogen placement); `local_min_score` = after local minimisation. Compare with `median_top1_score` of the crystal_control rows in D2: a docked decoy scoring clearly better than the minimised crystal pose means the scoring function (or receptor preparation) prefers the decoy.

## D2  search settings (each row: N seeds)

| ligand | box | exhaustiveness | n | median_top1_rmsd | min_top1_rmsd | n_top1_le_2A | median_best_of_9 | median_top1_score |
|---|---|---|---|---|---|---|---|---|
| ILP_default | 29.0 | 8 | 5 | 9.83 | 3.55 | 0 | 1.1 | -7.749 |
| ILP_default | 29.0 | 32 | 5 | 3.55 | 2.0 | 1 | 1.25 | -8.406 |
| ILP_default | 39.0 | 8 | 5 | 9.87 | 0.83 | 1 | 0.96 | -7.582 |
| ILP_default | 39.0 | 32 | 5 | 1.83 | 1.24 | 4 | 0.79 | -8.798 |
| RDKit_Meeko_naive | 29.0 | 8 | 5 | 1.86 | 1.82 | 5 | 1.04 | -8.721 |
| RDKit_Meeko_naive | 29.0 | 32 | 5 | 1.86 | 1.83 | 3 | 0.98 | -8.834 |
| RDKit_Meeko_naive | 39.0 | 8 | 5 | 1.87 | 1.79 | 4 | 1.07 | -8.77 |
| RDKit_Meeko_naive | 39.0 | 32 | 5 | 1.87 | 1.82 | 4 | 1.29 | -8.814 |
| crystal_control | 29.0 | 8 | 5 | 3.25 | 3.1 | 0 | 0.82 | -8.395 |
| crystal_control | 29.0 | 32 | 5 | 3.25 | 3.14 | 0 | 0.88 | -8.44 |
| crystal_control | 39.0 | 8 | 5 | 3.34 | 0.8 | 2 | 0.91 | -8.483 |
| crystal_control | 39.0 | 32 | 5 | 3.26 | 0.65 | 1 | 0.93 | -8.439 |

Reading: if raising exhaustiveness/box rescues the crystal control, the benchmark protocol (exhaustiveness 8) was too weak for this ligand; if the control still fails while `median_top1_score` is *better* than the crystal-pose score in D1, the scoring function prefers a decoy.

