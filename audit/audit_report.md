# Audit report

| check | status | detail |
|---|---|---|
| version flask | PASS | pinned 3.1.3, installed 3.1.3 |
| version rdkit | PASS | pinned 2026.9.3, installed 2026.9.3 |
| version chembl-webresource-client | SKIP | not installed (ChEMBL features unavailable) |
| version meeko | PASS | pinned 0.8.0, installed 0.8.0 |
| version gemmi | PASS | pinned 0.7.5, installed 0.7.5 |
| version dimorphite-dl | PASS | pinned 2.1.0, installed 2.1.0 |
| version numpy | PASS | pinned 2.5.3, installed 2.5.3 |
| version scipy | PASS | pinned 1.18.1, installed 1.18.1 |
| pytest (offline) | PASS | 26 passed, 1 deselected, 1 warning in 6.27s |
| removed features absent from code/UI | PASS |  |
| descriptors equal direct RDKit calls | PASS | 9 real ligands, 0 mismatches |
| every IntelligentLigPrep PDBQT state parses, has valid atom types and a consistent torsion tree | PASS | 367 ILP states, 0 problems; 288 comparator states listed in prepqc.csv |
| RMSD atom-mapping audit (positive + negative controls from real crystal ligands) | PASS | 47 controls, 0 unexpected |
| raw benchmark files match recorded SHA-256 | PASS |  |
| frozen benchmark inputs match INPUTS.sha256 | PASS | 26 files (8 original mmCIF); mismatches: none |
| every reference ligand is complete and matches its CIF formula | PASS | 9 ligand cases |
| every manifest complex has its crystal ligand file | PASS |  |
| crystal ligand identity vs wwPDB component descriptors | SKIP | --no-network |
| ChEMBL ID -> name / MW | SKIP | --no-network |
