"""ligprep.pipeline — ChEMBL ID -> prepared ligand(s) + structural QC report (JSON-serialisable)."""
from __future__ import annotations
import time
from typing import Optional
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from . import core, qc, descriptors, chembl, __version__


def _svg(smiles: str, w=420, h=300) -> Optional[str]:
    try:
        m = Chem.MolFromSmiles(smiles)
        rdDepictor.Compute2DCoords(m)
        d = rdMolDraw2D.MolDraw2DSVG(w, h)
        d.drawOptions().addStereoAnnotation = True
        d.DrawMolecule(m); d.FinishDrawing()
        return d.GetDrawingText()
    except Exception:                      # noqa: BLE001
        return None


def prepare_smiles_report(smiles: str, options: Optional[core.PrepOptions] = None,
                          chembl_mw: Optional[float] = None) -> dict:
    """Core report for any SMILES (used by the web app, the benchmark and the tests)."""
    res = core.prepare_ligand(smiles, options)
    parent = Chem.MolFromSmiles(res.std.parent_smiles)
    desc = descriptors.compute_descriptors(parent)
    mol_checks = qc.molecule_checks(res, chembl_mw, desc["MW"])
    pa = descriptors.pains_alerts(parent)
    mol_checks.append(qc._c("Chemical state", "pains", "PAINS filter (Baell & Holloway A/B/C)",
                            "not_assessed" if not pa["available"] else ("warn" if pa["n_alerts"] else "pass"),
                            "catalogue unavailable" if not pa["available"] else f"{pa['n_alerts']} alert(s)",
                            ", ".join(pa["alerts"]) if pa["available"] and pa["alerts"] else ""))
    states = []
    for sv in res.states:
        checks = qc.state_checks(sv)
        states.append({
            "index": sv.index, "label": sv.label, "smiles": sv.smiles, "net_charge": sv.net_charge,
            "pdb_embedded": Chem.MolToPDBBlock(sv.build.mol_embedded),
            "pdb_minimised": Chem.MolToPDBBlock(sv.build.mol),
            "pdbqt": sv.pdbqt, "forcefield": sv.build.forcefield,
            "energy_kcal_mol": round(sv.build.energy, 2), "qc": checks, "qc_summary": qc.summarise(checks),
            "warnings": sv.build.warnings,
        })
    return {
        "version": __version__, "tool_versions": core.versions(), "svg_2d": _svg(res.std.parent_smiles),
        "options": res.options.__dict__,
        "parent_smiles": res.std.parent_smiles, "input_smiles": res.std.input_smiles,
        "standardisation": {k: getattr(res.std, k) for k in
                            ("n_fragments_in", "removed_fragments", "neutralised", "cleanup_changed", "net_charge")},
        "tautomers": {k: res.tautomers[k] for k in ("n_tautomers", "status", "truncated", "canonical_differs", "tautomers")},
        "stereo": res.stereo,
        "protonation": {k: res.protonation.get(k) for k in ("tool", "ph", "n_plausible", "states", "rejected")},
        "protonation_by_tautomer": {k: {"n_plausible": v["n_plausible"], "states": v["states"]} for k, v in res.protonation_by_tautomer.items()},
        "molecule_qc": mol_checks, "molecule_qc_summary": qc.summarise(mol_checks),
        "states": states, "warnings": res.warnings, "truncated_states": res.truncated_states,
        "descriptors": desc, "rules": descriptors.rule_flags(desc), "pains": descriptors.pains_alerts(parent),
        "not_performed": ["multi-conformer ensembles", "receptor preparation",
                          *([] if res.options.tautomer == "enumerate" else ["tautomer enumeration (reported only)"])],
    }


def run_ligand_pipeline(chembl_id: str, options: Optional[core.PrepOptions] = None) -> dict:
    t0 = time.time()
    cid = chembl_id.strip().upper()
    meta = chembl.fetch_ligand(cid)
    rep = prepare_smiles_report(meta["smiles"], options, meta.get("chembl_mw_freebase"))
    rep.update({"chembl_id": cid, "meta": meta, "svg_2d": _svg(rep["parent_smiles"]),
                "similar_ligands": chembl.fetch_similar(rep["parent_smiles"]),
                "processing_time_s": round(time.time() - t0, 2)})
    return rep
