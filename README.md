---
title: IntelligentLigPrep
emoji: 💊
colorFrom: blue
colorTo: indigo
sdk: docker
app_port: 7860
pinned: false
---

# IntelligentLigPrep

A reproducible ligand-preparation and structural quality-control (QC) workflow for docking: ligand standardisation, explicit
protonation / tautomer / stereochemistry handling, 3D generation (ETKDGv3 + MMFF94), Meeko PDBQT preparation and transparent
structure-level checks, available as a web application and as a Python package. It reports measurements and published rule
flags only: no composite score and no prediction of binding, activity or ADMET.

## Live applications

- **Render:** https://intelligentligprep.onrender.com/
- **Hugging Face:** https://huggingface.co/spaces/StructBioinfo/intelligent_ligand_preparation
## Visual reporting

The interface includes:

- A structural QC summary showing counts by status, without a composite score.
- Molecular property visualisations with Lipinski and Veber reference thresholds.
- A preparation workflow indicator derived from recorded QC checks.
- A summary of the comparative benchmark results.

These visualisations are descriptive. They do not predict binding affinity, docking success or biological activity.
## Source code

https://github.com/rihabmahjoub/IntelligentLigPrep  
Citation: Mahjoub R, Mahjoub G, Khamessi O, Ghedira K. IntelligentLigPrep: a reproducible ligand-preparation and structural
quality-control workflow, with comparative redocking benchmarking (in preparation, 2026). BIMS-Lab, Institut Pasteur de Tunis.

## Reproduce the benchmark
See `benchmarks/README.md`. Pinned inputs and checksums: `benchmarks/results/INPUTS.sha256`, `benchmarks/results/MANIFEST.sha256`,
`benchmarks/diagnostics/MANIFEST.sha256`. Diagnostics: `python benchmarks/diagnose_case.py` then `python benchmarks/diagnostics_summary.py`.

## Scope and limits (also shown in the interface)
* Dimorphite-DL uses a generic substructure pKa table; it is not a molecule-specific pKa predictor.
* RDKit tautomer canonicalisation is a scoring heuristic, not a pH-specific prediction.
* One MMFF94 conformer per state; no conformer ensembles. Receptor preparation and docking are out of scope.
* Elements outside H, B, C, N, O, F, Si, P, S, Cl, Br, I are rejected (no AutoDock atom types / parameters).
* The redocking benchmark is a nine-case comparison with Vina only; it does not guarantee docking success for any ligand.
