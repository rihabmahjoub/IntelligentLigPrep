import json, os, re
import pytest
from app import app

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
c = app.test_client()


def test_health():
    r = c.get("/health").get_json()
    assert r["status"] == "ok" and r["tools"]["rdkit"]


def test_analyze_smiles():
    r = c.post("/analyze", json={"smiles": "CN1CCC[C@H]1c1cccnc1"})
    d = r.get_json()
    assert r.status_code == 200 and d["states"][0]["pdbqt"].startswith("REMARK")


def test_analyze_rejects_bad_input():
    assert c.post("/analyze", json={"smiles": "xx"}).status_code == 400
    assert c.post("/analyze", json={"chembl_id": "abc"}).status_code == 400
    assert c.post("/analyze", json={"smiles": "CCO", "options": {"tautomer": "bogus"}}).status_code == 400
    assert c.post("/analyze", json={"smiles": "C" * 500}).status_code == 400


def test_download_sanitises_name():
    r = c.post("/download", json={"text": "x", "name": "../../etc/passwd"})
    assert "/" not in r.headers["Content-Disposition"].split("filename=")[1]


def test_no_removed_features_in_ui_or_backend():
    forbidden = re.compile(r"vina estimate|estimated_dg|random forest|gradient boosting|docking.readiness|likely binder|composite|radar|admet|chart\.js|scikit|joblib|model\.pkl", re.I)
    for rel in ("templates/index.html", "static/app.js", "app.py", "requirements.txt", "Dockerfile"):
        txt = open(os.path.join(ROOT, rel)).read()
        # the sentence declaring that these are NOT offered is allowed in the UI text
        txt = txt.replace("no prediction of binding, activity, ADMET or \"docking readiness\"", "").replace("There is no composite score", "").replace("no composite score is computed", "")
        assert not forbidden.search(txt), (rel, forbidden.search(txt).group(0))


@pytest.mark.network
def test_chembl_imatinib():
    r = c.post("/analyze", json={"chembl_id": "CHEMBL941"})
    assert r.status_code == 200 and "imatinib" in r.get_json()["meta"]["pref_name"].lower()
