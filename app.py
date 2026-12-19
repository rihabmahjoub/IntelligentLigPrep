"""IntelligentLigPrep — Flask application.

Endpoints
  GET  /                      main page
  POST /analyze               {chembl_id | smiles, options{ph,tautomer,protomer,stereo}} -> preparation + QC report
  GET  /api/compound/<id>     same, by ChEMBL ID, default options
  POST /download              {text, name} -> file download (PDB / PDBQT)
  GET  /health                version information
"""
import io
import os
import re
import traceback

from flask import Flask, jsonify, render_template, request, send_file

from ligprep import __version__, core
from ligprep.pipeline import prepare_smiles_report, run_ligand_pipeline

app = Flask(__name__)
_CHEMBL_RE = re.compile(r"^CHEMBL\d+$", re.IGNORECASE)
_NAME_RE = re.compile(r"[^A-Za-z0-9._-]")
MAX_SMILES_LEN = 400


def _options(body: dict) -> core.PrepOptions:
    o = body.get("options") or {}
    opt = core.PrepOptions(
        ph=float(o.get("ph", 7.4)),
        tautomer=str(o.get("tautomer", "as_given")),
        protomer=str(o.get("protomer", "first")),
        stereo=str(o.get("stereo", "report")),
    )
    opt.validate()
    return opt


@app.route("/", methods=["GET"])
def index():
    return render_template("index.html", version=__version__)


@app.route("/analyze", methods=["POST"])
def analyze():
    try:
        body = request.get_json(silent=True) or {}
        opt = _options(body)
        smiles = (body.get("smiles") or "").strip()
        if smiles:
            if len(smiles) > MAX_SMILES_LEN:
                raise ValueError(f"SMILES longer than {MAX_SMILES_LEN} characters.")
            data = prepare_smiles_report(smiles, opt)
            data["chembl_id"] = None
            return jsonify(data)
        cid = (body.get("chembl_id") or "").strip().upper()
        if not _CHEMBL_RE.match(cid):
            raise ValueError("Provide a ChEMBL ID (CHEMBL followed by digits) or a SMILES string.")
        return jsonify(run_ligand_pipeline(cid, opt))
    except (ValueError, core.PrepError) as e:
        return jsonify({"error": str(e)}), 400
    except Exception as e:                                   # noqa: BLE001
        traceback.print_exc()
        return jsonify({"error": "Preparation failed due to an internal error; see the server log."}), 500


@app.route("/api/compound/<chembl_id>", methods=["GET"])
def api_compound(chembl_id):
    try:
        if not _CHEMBL_RE.match(chembl_id):
            raise ValueError("Invalid ChEMBL ID.")
        return jsonify({"status": "ok", "data": run_ligand_pipeline(chembl_id)})
    except (ValueError, core.PrepError) as e:
        return jsonify({"status": "error", "error": str(e)}), 400
    except Exception as e:                                   # noqa: BLE001
        traceback.print_exc()
        return jsonify({"status": "error", "error": "Internal error; see the server log."}), 500


@app.route("/download", methods=["POST"])
def download():
    body = request.get_json(silent=True) or {}
    text = body.get("text", "")
    if not text:
        return jsonify({"error": "No data."}), 400
    name = _NAME_RE.sub("_", str(body.get("name") or "ligand"))[:80]
    return send_file(io.BytesIO(text.encode("utf-8")), mimetype="text/plain", as_attachment=True, download_name=name)


@app.route("/health", methods=["GET"])
def health():
    return jsonify({"status": "ok", "service": "IntelligentLigPrep", "version": __version__, "tools": core.versions()})


if __name__ == "__main__":
    app.run(debug=False, host="0.0.0.0", port=int(os.environ.get("PORT", 7860)))
