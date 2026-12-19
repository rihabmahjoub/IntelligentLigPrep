"""ligprep.chembl — ChEMBL retrieval (client first, REST fallback, on-disk cache)."""
from __future__ import annotations
import json, logging, os
from urllib.parse import quote as url_quote
import requests
from .core import PrepError

logger = logging.getLogger(__name__)
_BASE = "https://www.ebi.ac.uk/chembl/api/data"
_TIMEOUT, _SIM_TIMEOUT = (15, 30), (8, 15)
_CACHE_FILE = os.environ.get("LIGPREP_CACHE", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "chembl_cache.json"))
_SESSION = requests.Session()
_SESSION.headers.update({"Accept": "application/json", "User-Agent": "IntelligentLigPrep/1.0"})

_client = None
try:
    from chembl_webresource_client.new_client import new_client as _cc
    if _cc is not None and hasattr(_cc, "molecule"):
        _client = _cc
except Exception as exc:                   # noqa: BLE001
    logger.warning("chembl_webresource_client unavailable: %s", exc)

_cache = {}
try:
    if os.path.exists(_CACHE_FILE):
        _cache = json.load(open(_CACHE_FILE))
except Exception as exc:                   # noqa: BLE001
    logger.warning("Cache load failed: %s", exc)


def _save(cid, rec):
    try:
        rec = dict(rec); rec.setdefault("retrieved_at_utc", __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(timespec="seconds"))
        _cache[cid] = rec
        json.dump(_cache, open(_CACHE_FILE, "w"))
    except Exception as exc:               # noqa: BLE001
        logger.warning("Cache save failed: %s", exc)


def fetch_ligand(chembl_id: str) -> dict:
    if chembl_id in _cache:
        return _cache[chembl_id]
    rec, last = None, "unknown"
    if _client is not None:
        try:
            rec = _client.molecule.get(chembl_id)
        except Exception as exc:           # noqa: BLE001
            last = str(exc)
    if not rec:
        for url in (f"{_BASE}/molecule/{chembl_id}.json", f"{_BASE}/molecule/{chembl_id}/?format=json"):
            try:
                r = _SESSION.get(url, timeout=_TIMEOUT)
                if r.status_code == 404:
                    raise PrepError(f"'{chembl_id}' not found in ChEMBL.")
                if r.status_code == 200:
                    rec = r.json(); break
                last = f"HTTP {r.status_code}"
            except PrepError:
                raise
            except Exception as exc:       # noqa: BLE001
                last = str(exc)
    if not rec:
        raise PrepError(f"Could not retrieve {chembl_id} from ChEMBL ({last[:120]}).")
    st = rec.get("molecule_structures") or {}
    if not st.get("canonical_smiles"):
        raise PrepError(f"No structure (SMILES) available for {chembl_id}.")
    pr = rec.get("molecule_properties") or {}
    out = {
        "smiles": str(st["canonical_smiles"]),
        "inchi_key": str(st.get("standard_inchi_key") or "N/A"),
        "pref_name": str(rec.get("pref_name") or chembl_id),
        "max_phase": rec.get("max_phase"), "molecule_type": str(rec.get("molecule_type") or "Unknown"),
        "chembl_mw_freebase": pr.get("mw_freebase"),
    }
    _save(chembl_id, out)
    return out


def fetch_similar(smiles: str, threshold: int = 70, limit: int = 5) -> list:
    rows = []
    try:
        if _client is not None:
            res = _client.similarity.filter(smiles=smiles, similarity=threshold).only(
                ["molecule_chembl_id", "similarity", "pref_name"])[: limit + 2]
        else:
            r = _SESSION.get(f"{_BASE}/similarity/{url_quote(smiles, safe='')}/{threshold}.json?limit={limit + 2}",
                             timeout=_SIM_TIMEOUT)
            res = r.json().get("molecules", []) if r.status_code == 200 else []
        for x in res:
            if x.get("molecule_chembl_id"):
                rows.append({"chembl_id": x["molecule_chembl_id"], "similarity": round(float(x.get("similarity", 0)), 1),
                             "name": x.get("pref_name") or x["molecule_chembl_id"]})
    except Exception as exc:               # noqa: BLE001
        logger.warning("Similarity search failed: %s", exc)
    return rows[:limit]
