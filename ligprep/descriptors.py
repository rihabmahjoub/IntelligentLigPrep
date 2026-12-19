"""ligprep.descriptors — descriptive properties only (no scores, no predictions of activity)."""
from __future__ import annotations
import os, sys, logging
from rdkit import Chem, RDConfig
from rdkit.Chem import Descriptors, rdMolDescriptors, QED
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

logger = logging.getLogger(__name__)

_sascorer = None
try:
    sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
    import sascorer as _sascorer          # Ertl & Schuffenhauer 2009 (RDKit Contrib)
except Exception as exc:                  # pragma: no cover
    logger.warning("sascorer unavailable (%s): SAScore will be reported as null.", exc)

_pains = None
try:
    _p = FilterCatalogParams()
    _p.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)   # PAINS A, B and C (Baell & Holloway 2010)
    _pains = FilterCatalog(_p)
except Exception as exc:                  # pragma: no cover
    logger.warning("PAINS catalogue unavailable: %s", exc)


def compute_descriptors(mol) -> dict:
    """Descriptors of the neutral standardised parent (RDKit definitions)."""
    m = Chem.RemoveHs(mol)
    sa = None
    if _sascorer is not None:
        try:
            sa = round(float(_sascorer.calculateScore(m)), 3)
        except Exception:                  # noqa: BLE001
            sa = None
    mw, logp = Descriptors.MolWt(m), Descriptors.MolLogP(m)
    hbd, hba = rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m)
    return {
        "MW": round(mw, 2), "LogP": round(logp, 2),                     # LogP = Wildman-Crippen
        "TPSA": round(Descriptors.TPSA(m), 2),
        "RotB": rdMolDescriptors.CalcNumRotatableBonds(m),
        "HBD": hbd, "HBA": hba,
        "Rings": rdMolDescriptors.CalcNumRings(m),
        "AromaticRings": rdMolDescriptors.CalcNumAromaticRings(m),
        "HeavyAtoms": m.GetNumHeavyAtoms(),
        "Fsp3": round(rdMolDescriptors.CalcFractionCSP3(m), 4),
        "QED": round(QED.qed(m), 4),
        "SAScore": sa,
        "MolRefractivity": round(Descriptors.MolMR(m), 2),
        "BertzComplexity": round(Descriptors.BertzCT(m), 1),
        "Formula": rdMolDescriptors.CalcMolFormula(m),
        "ExactMW": round(Descriptors.ExactMolWt(m), 4),
        "FormalCharge": Chem.GetFormalCharge(m),
    }


def rule_flags(d: dict) -> list:
    """Published rule definitions applied literally. Descriptive; they do not predict anything."""
    viol = [n for n, bad in (("MW > 500", d["MW"] > 500), ("LogP > 5", d["LogP"] > 5),
                             ("HBD > 5", d["HBD"] > 5), ("HBA > 10", d["HBA"] > 10)) if bad]
    return [
        {"rule": "Lipinski Ro5", "violations": len(viol), "detail": ", ".join(viol) or "none",
         "note": "uses Wildman-Crippen LogP, not the original calculated LogP"},
        {"rule": "Veber", "violations": int(d["RotB"] > 10) + int(d["TPSA"] > 140),
         "detail": f"RotB {d['RotB']} (≤10), TPSA {d['TPSA']} (≤140)", "note": ""},
    ]


def pains_alerts(mol) -> dict:
    if _pains is None:
        return {"available": False, "n_alerts": None, "alerts": []}
    alerts = [e.GetDescription() for e in _pains.GetMatches(Chem.RemoveHs(mol))]
    return {"available": True, "n_alerts": len(alerts), "alerts": alerts[:10]}
