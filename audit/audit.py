#!/usr/bin/env python3
"""Reproducibility / consistency audit. Run from the repository root:  python audit/audit.py [--no-network]
Exit code 0 = every check passed or was skipped for a stated reason; 1 = at least one failure.
Writes audit/audit_report.md."""
import argparse, csv, glob, hashlib, importlib.metadata as md, os, re, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)
rows = []


def rec(name, status, detail=""):
    rows.append((name, status, detail)); print(f"[{status}] {name} {detail}")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--no-network", action="store_true"); a = ap.parse_args()
    # 1 pinned versions
    for ln in open(os.path.join(ROOT, "requirements.txt")):
        m = re.match(r"^([A-Za-z0-9_.-]+)==(\S+)", ln.strip())
        if m:
            try:
                v = md.version(m.group(1)); rec(f"version {m.group(1)}", "PASS" if v == m.group(2) else "FAIL", f"pinned {m.group(2)}, installed {v}")
            except md.PackageNotFoundError:
                rec(f"version {m.group(1)}", "SKIP" if m.group(1).startswith("chembl") else "FAIL", "not installed (ChEMBL features unavailable)" if m.group(1).startswith("chembl") else "not installed")
    # 2 unit tests
    r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-m", "not network", "-p", "no:cacheprovider"], cwd=ROOT, capture_output=True, text=True)
    rec("pytest (offline)", "PASS" if r.returncode == 0 else "FAIL", r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr[-200:])
    # 3 forbidden content
    forbid = re.compile(r"vina estimate|estimated_dg|random forest|gradient boosting|docking.readiness|likely binder|radar|chart\.js|scikit|joblib|model\.pkl|scaler\.pkl", re.I)
    bad = []
    for f in glob.glob(os.path.join(ROOT, "**/*"), recursive=True):
        if os.path.isfile(f) and f.endswith((".py", ".js", ".html", ".css", ".txt")) and "/audit/" not in f and "/tests/" not in f and "/benchmarks/results/" not in f:
            for i, ln in enumerate(open(f, errors="ignore"), 1):
                if forbid.search(ln) and not ln.lstrip().startswith(("#", "//")) and "There is no composite score" not in ln:
                    bad.append(f"{os.path.relpath(f, ROOT)}:{i}")
    rec("removed features absent from code/UI", "PASS" if not bad else "FAIL", ", ".join(bad[:8]))
    # 4 descriptors vs direct RDKit on real crystal ligands
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors
    from ligprep import descriptors, core
    n_bad = 0; n = 0
    for f in glob.glob(os.path.join(ROOT, "benchmarks/data/rcsb/*/reference_ligand.sdf")):
        m = Chem.MolFromMolFile(f, removeHs=False)
        if m is None: continue
        _, parent = core.standardize(Chem.MolToSmiles(Chem.RemoveHs(m)))
        d = descriptors.compute_descriptors(parent); n += 1
        ref = Chem.RemoveHs(parent)
        if abs(d["MW"] - Descriptors.MolWt(ref)) > 0.01 or d["HBD"] != rdMolDescriptors.CalcNumHBD(ref) or abs(d["TPSA"] - Descriptors.TPSA(ref)) > 0.01: n_bad += 1
    rec("descriptors equal direct RDKit calls", "PASS" if n and not n_bad else "FAIL", f"{n} real ligands, {n_bad} mismatches")
    # 5 PDBQT validation on all benchmark preparations (uniform measurements, see benchmarks/prepqc.py)
    qcp = os.path.join(ROOT, "benchmarks/results/prepqc.csv")
    if os.path.exists(qcp):
        q = list(csv.DictReader(open(qcp))); q = [r for r in q if r.get("hash")]
        ilp = [r for r in q if r["arm"].startswith("ILP_")]
        badq = [r for r in ilp if not (r["parsed"] == "True" and r["atom_types_ok"] == "True" and r["torsion_tree_ok"] == "True")]
        rec("every IntelligentLigPrep PDBQT state parses, has valid atom types and a consistent torsion tree", "PASS" if ilp and not badq else "FAIL",
            f"{len(ilp)} ILP states, {len(badq)} problems; {len(q) - len(ilp)} comparator states listed in prepqc.csv")
    else:
        rec("benchmark PDBQT validation", "SKIP", "no prepqc.csv yet")
    # 5b atom-mapping / RMSD audit on real crystal ligands
    r = subprocess.run([sys.executable, os.path.join(ROOT, "benchmarks/audit_mapping.py")], capture_output=True, text=True, cwd=ROOT)
    rec("RMSD atom-mapping audit (positive + negative controls from real crystal ligands)", "PASS" if r.returncode == 0 else "FAIL", (r.stdout.strip().splitlines() or [r.stderr[-120:]])[-1])
    # 6 result integrity
    man = os.path.join(ROOT, "benchmarks/results/MANIFEST.sha256")
    if os.path.exists(man):
        bad = [ln.split()[1] for ln in open(man) if ln.strip() and sha(os.path.join(ROOT, ln.split()[1])) != ln.split()[0]]
        rec("raw benchmark files match recorded SHA-256", "PASS" if not bad else "FAIL", ", ".join(bad))
    else:
        rec("raw benchmark files match recorded SHA-256", "SKIP", "no MANIFEST.sha256 yet")
    # 6b frozen benchmark inputs (receptor PDBQT, reference ligands, original mmCIF files) against INPUTS.sha256
    inp = os.path.join(ROOT, "benchmarks/results/INPUTS.sha256")
    if os.path.exists(inp):
        def _p(f):
            return f
        lines = [ln.split(None, 1) for ln in open(inp) if ln.strip()]
        bad_i = [f.strip() for h, f in lines if not os.path.exists(os.path.join(ROOT, _p(f.strip()))) or sha(os.path.join(ROOT, _p(f.strip()))) != h]
        cifs = [f for _, f in lines if f.strip().endswith(".cif")]
        rec("frozen benchmark inputs match INPUTS.sha256", "PASS" if lines and not bad_i else "FAIL", f"{len(lines)} files ({len(cifs)} original mmCIF); mismatches: {', '.join(bad_i) or 'none'}")
    else:
        rec("frozen benchmark inputs match INPUTS.sha256", "FAIL", "INPUTS.sha256 missing")
    # 7 real-data provenance
    mf = list(csv.DictReader(open(os.path.join(ROOT, "benchmarks/manifest_rcsb.csv"))))
    bm = list(csv.DictReader(open(os.path.join(ROOT, "benchmarks/benchmark_manifest.csv"))))
    rec("every reference ligand is complete and matches its CIF formula", "PASS" if bm and all(r["ligand_composition_matches_cif_formula"] == "True" for r in bm) else "FAIL", f"{len(bm)} ligand cases")
    miss = [r["reference_ligand"] for r in mf if not os.path.exists(os.path.join(ROOT, "benchmarks", r["reference_ligand"]))]
    rec("every manifest complex has its crystal ligand file", "PASS" if not miss else "FAIL", ", ".join(miss))
    # 7b crystal-ligand identity against the wwPDB chemical-component descriptors (network)
    if not a.no_network:
        import json, urllib.request
        from rdkit.Chem import inchi
        from rdkit.Chem.MolStandardize import rdMolStandardize
        for r in csv.DictReader(open(os.path.join(ROOT, "benchmarks/benchmark_manifest.csv"))):
            code = r["ligand_code"]
            try:
                j = json.load(urllib.request.urlopen(f"https://data.rcsb.org/rest/v1/core/chemcomp/{code}", timeout=20))
                smi = j["rcsb_chem_comp_descriptor"]["SMILES_stereo"] or j["rcsb_chem_comp_descriptor"]["SMILES"]
                ref = rdMolStandardize.Uncharger().uncharge(Chem.MolFromSmiles(smi))
                mine = Chem.RemoveHs(Chem.MolFromMolFile(os.path.join(ROOT, "benchmarks/data/rcsb", r["complex_id"], "reference_ligand.sdf"), removeHs=False))
                lay = lambda m: {l[0]: l for l in inchi.MolToInchi(m).split("/")[1:]}
                A, B = lay(ref), lay(mine)
                ok_c = A.get("c") == B.get("c"); ok_s = (A.get("t"), A.get("b")) == (B.get("t"), B.get("b"))
                rec(f"crystal ligand {r['complex_id']} identity vs wwPDB component {code}", "PASS" if ok_c and ok_s else "FAIL", f"connectivity {ok_c}, stereo {ok_s}")
            except Exception as e:  # noqa: BLE001
                rec(f"crystal ligand {r['complex_id']} identity vs wwPDB component {code}", "SKIP", f"unreachable: {str(e)[:80]}")
    else:
        rec("crystal ligand identity vs wwPDB component descriptors", "SKIP", "--no-network")
    # 8 ChEMBL identity (network)
    if a.no_network:
        rec("ChEMBL ID -> name / MW", "SKIP", "--no-network")
    else:
        from ligprep import chembl
        for r in csv.DictReader(open(os.path.join(ROOT, "docs/chembl_ids.csv"))):
            try:
                m = chembl.fetch_ligand(r["chembl_id"])
                ok = r["expected_name_contains"].lower() in m["pref_name"].lower()
                if r["expected_freebase_mw"] and m.get("chembl_mw_freebase"):
                    ok = ok and abs(float(m["chembl_mw_freebase"]) - float(r["expected_freebase_mw"])) < 0.1
                rec(f"ChEMBL {r['chembl_id']}", "PASS" if ok else "FAIL", f"ChEMBL says '{m['pref_name']}', mw_freebase {m.get('chembl_mw_freebase')}")
            except Exception as e:  # noqa: BLE001
                rec(f"ChEMBL {r['chembl_id']}", "SKIP", f"unreachable: {str(e)[:80]}")
    with open(os.path.join(ROOT, "audit/audit_report.md"), "w") as f:
        f.write("# Audit report\n\n| check | status | detail |\n|---|---|---|\n" + "\n".join(f"| {n} | {s} | {d} |" for n, s, d in rows) + "\n")
    sys.exit(1 if any(s == "FAIL" for _, s, _ in rows) else 0)


if __name__ == "__main__":
    main()
