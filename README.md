---
title: IntelligentLigPrep
emoji: 💊
colorFrom: blue
colorTo: indigo
sdk: docker
app_port: 7860
---

# IntelligentLigPrep

A reproducible ligand-preparation and structural quality-control (QC) workflow for docking: ligand standardisation, explicit
protonation / tautomer / stereochemistry handling, 3D generation (ETKDGv3 + MMFF94), Meeko PDBQT preparation and transparent
structure-level checks, available as a web application and as a Python package. It reports measurements and published rule
flags only: no composite score and no prediction of binding, activity or ADMET.

Live application: https://huggingface.co/spaces/StructBioinfo/intelligent_ligand_preparation  
Source code: https://github.com/rihabmahjoub/IntelligentLigPrep  
Render deployment: to be added if/when deployed.  
Citation: Mahjoub R, Mahjoub G, Khamessi O, Ghedira K. IntelligentLigPrep: a reproducible ligand-preparation and structural
quality-control workflow, with comparative redocking benchmarking (in preparation, 2026). BIMS-Lab, Institut Pasteur de Tunis.

## Layout
```
app.py                 Flask app (POST /analyze, GET /api/compound/<id>, POST /download, GET /health)
ligprep/               core (standardise, tautomers, protomers, stereo, 3D, PDBQT), qc, descriptors, chembl, pipeline
templates/, static/    web interface
benchmarks/            redocking benchmark on 8 RCSB entries / 9 ligand cases (see benchmarks/README.md)
benchmarks/diagnostics/  extended diagnostics of the 1M17 and 5LOF crystal controls (Table S7, Fig. S7)
audit/                 consistency audit (checksums, mapping controls, wwPDB / ChEMBL identity checks)
supplementary/         supplementary tables
tests/                 pytest (real molecules only)
Dockerfile, render.yaml  deployment on Render (Docker)
```

## Run locally
```bash
python -m venv venv && source venv/bin/activate
pip install -r requirements.txt
python app.py                      # http://localhost:7860   (set PORT to change)
python -m pytest -m "not network"  # 26 tests
python audit/audit.py              # full audit (needs internet for the wwPDB / ChEMBL checks); --no-network for offline
```

## Deploy on Render
Push the repository to GitHub, then in Render choose *New > Blueprint* (uses `render.yaml`) or *New > Web Service* with
runtime *Docker*, health-check path `/health`. The container listens on `$PORT`. The free plan sleeps after inactivity
and has limited memory: test the largest ligands and the enumeration options before relying on it.

## Reproduce the benchmark
See `benchmarks/README.md`. Pinned inputs and checksums: `benchmarks/results/INPUTS.sha256`, `benchmarks/results/MANIFEST.sha256`,
`benchmarks/diagnostics/MANIFEST.sha256`. Diagnostics: `python benchmarks/diagnose_case.py` then `python benchmarks/diagnostics_summary.py`.

## Scope and limits (also shown in the interface)
* Dimorphite-DL uses a generic substructure pKa table; it is not a molecule-specific pKa predictor.
* RDKit tautomer canonicalisation is a scoring heuristic, not a pH-specific prediction.
* One MMFF94 conformer per state; no conformer ensembles. Receptor preparation and docking are out of scope.
* Elements outside H, B, C, N, O, F, Si, P, S, Cl, Br, I are rejected (no AutoDock atom types / parameters).
* The redocking benchmark is a nine-case comparison with Vina only; it does not guarantee docking success for any ligand.
