"""
ligprep.core — ligand preparation steps with explicit, reported decisions.

Order of operations (each step reports what it did):
  1. standardise   : sanitise, RDKit cleanup, keep largest organic fragment, neutralise
  2. tautomers     : enumerate (reported); policy: as_given | canonical | enumerate
  3. protonation   : Dimorphite-DL at a stated pH; policy: first | enumerate
  4. stereochemistry: report undefined centres; policy: report | enumerate
  5. 3D            : RDKit ETKDGv3 (fixed seed) + MMFF94 (UFF only if MMFF has no parameters)
  6. PDBQT         : Meeko (AutoDock atom types, Gasteiger charges, torsion tree) + round-trip check

Nothing here predicts activity. Nothing is silently skipped: every fallback is returned
as a warning.
"""
from __future__ import annotations

import logging
import math
import re
import sys
from dataclasses import dataclass, field, asdict
from typing import List, Optional

import numpy as np
from rdkit import Chem, __version__ as _rdkit_version
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions   # noqa: deprecated path, still the working one in RDKit 2026.09

logger = logging.getLogger(__name__)

# ── optional heavy dependencies (reported, never faked) ───────────────────────
try:
    from dimorphite_dl import protonate_smiles as _dimorphite_protonate
    import dimorphite_dl as _dimorphite_mod
    DIMORPHITE_OK = True
except Exception as _exc:                               # pragma: no cover
    DIMORPHITE_OK, _dimorphite_protonate, _dimorphite_mod = False, None, None
    logger.warning("Dimorphite-DL unavailable: %s", _exc)

try:
    import meeko as _meeko
    from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate
    MEEKO_OK = True
except Exception as _exc:                               # pragma: no cover
    MEEKO_OK, _meeko = False, None
    logger.warning("Meeko unavailable: %s", _exc)


class PrepError(ValueError):
    """Raised when a ligand cannot be prepared; message is user-facing."""


# Elements with AutoDock4/Vina atom types available through Meeko.
SUPPORTED_ATOMIC_NUMBERS = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
AD4_TYPES = {"A", "C", "N", "NA", "OA", "SA", "S", "P", "F", "Cl", "Br", "I", "HD", "H", "B", "Si",
             "Zn", "Fe", "Mg", "Ca", "Mn", "G0", "G1", "G2", "G3", "CG0", "CG1", "CG2", "CG3", "W"}


def versions() -> dict:
    out = {"python": sys.version.split()[0], "rdkit": _rdkit_version}
    out["meeko"] = getattr(_meeko, "__version__", None) if MEEKO_OK else None
    try:
        from importlib.metadata import version
        out["dimorphite_dl"] = version("dimorphite-dl") if DIMORPHITE_OK else None
        out["gemmi"] = version("gemmi")
    except Exception:
        out.setdefault("dimorphite_dl", None)
    return out


# ═════════════════════════════════════════════════════════════════════════════
# Options
# ═════════════════════════════════════════════════════════════════════════════
@dataclass
class PrepOptions:
    ph: float = 7.4
    tautomer: str = "as_given"      # as_given | canonical | enumerate
    protomer: str = "first"         # first | enumerate
    stereo: str = "report"          # report | enumerate
    max_states: int = 8             # hard cap on prepared states
    max_tautomers: int = 50         # RDKit enumeration cap (status reported)
    seed: int = 42
    ff_max_iters: int = 2000

    def validate(self) -> "PrepOptions":
        if self.tautomer not in ("as_given", "canonical", "enumerate"):
            raise PrepError("tautomer must be as_given, canonical or enumerate")
        if self.protomer not in ("first", "enumerate"):
            raise PrepError("protomer must be first or enumerate")
        if self.stereo not in ("report", "enumerate"):
            raise PrepError("stereo must be report or enumerate")
        if not (1 <= int(self.max_states) <= 16):
            raise PrepError("max_states must be between 1 and 16")
        if not (0.0 <= float(self.ph) <= 14.0):
            raise PrepError("pH must be between 0 and 14")
        return self


# ═════════════════════════════════════════════════════════════════════════════
# 1. Standardisation
# ═════════════════════════════════════════════════════════════════════════════
@dataclass
class StdResult:
    input_smiles: str
    parent_smiles: str
    n_fragments_in: int
    removed_fragments: List[str]
    neutralised: bool
    cleanup_changed: bool
    net_charge: int
    unsupported_elements: List[str] = field(default_factory=list)


def _canon(mol) -> str:
    return Chem.MolToSmiles(mol)


def standardize(smiles: str) -> (StdResult, Chem.Mol):
    """Keep the largest organic fragment (removes counter-ions/solvents) and neutralise."""
    if not isinstance(smiles, str) or not smiles.strip():
        raise PrepError("Empty SMILES.")
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None or mol.GetNumAtoms() == 0:
        raise PrepError("RDKit could not parse/sanitise the input SMILES.")
    n_frag = len(Chem.GetMolFrags(mol))
    cleaned = rdMolStandardize.Cleanup(mol)
    cleanup_changed = _canon(cleaned) != _canon(mol)

    fragments = [_canon(f) for f in Chem.GetMolFrags(cleaned, asMols=True)]
    parent = rdMolStandardize.LargestFragmentChooser(preferOrganic=True).choose(cleaned)
    parent_pre = _canon(parent)
    if not any(a.GetAtomicNum() == 6 for a in parent.GetAtoms()):
        raise PrepError("No organic (carbon-containing) fragment found in the input.")
    removed = list(fragments)
    if parent_pre in removed:
        removed.remove(parent_pre)
    uncharged = rdMolStandardize.Uncharger(canonicalOrder=True).uncharge(parent)
    Chem.SanitizeMol(uncharged)
    parent_smi = _canon(uncharged)
    elems = sorted({a.GetSymbol() for a in uncharged.GetAtoms()
                    if a.GetAtomicNum() not in SUPPORTED_ATOMIC_NUMBERS})
    res = StdResult(
        input_smiles=smiles.strip(), parent_smiles=parent_smi, n_fragments_in=n_frag,
        removed_fragments=removed, neutralised=parent_smi != parent_pre,
        cleanup_changed=cleanup_changed, net_charge=Chem.GetFormalCharge(uncharged),
        unsupported_elements=elems)
    return res, uncharged


# ═════════════════════════════════════════════════════════════════════════════
# 2. Stereochemistry (perception, optional enumeration)
# ═════════════════════════════════════════════════════════════════════════════
def _invertible_n(mol, idx) -> bool:
    """Sp3 amine / ammonium N with at least one H or <=3 heavy neighbours: configuration is not
    configurationally stable (inversion or proton exchange), so it is never treated as a stereocentre."""
    a = mol.GetAtomWithIdx(idx)
    return a.GetAtomicNum() == 7 and (a.GetTotalNumHs() > 0 or a.GetDegree() <= 3)


def stereo_report(mol) -> dict:
    """Count specified/unspecified tetrahedral centres and double bonds (new RDKit stereo perception).
    Invertible nitrogen centres (amines, protonated amines) are ignored."""
    info = Chem.FindPotentialStereo(mol)
    out = {"tetrahedral_specified": 0, "tetrahedral_unspecified": 0,
           "double_bond_specified": 0, "double_bond_unspecified": 0}
    for s in info:
        spec = s.specified == Chem.StereoSpecified.Specified
        if s.type == Chem.StereoType.Atom_Tetrahedral:
            if _invertible_n(mol, s.centeredOn):
                continue
            out["tetrahedral_specified" if spec else "tetrahedral_unspecified"] += 1
        elif s.type == Chem.StereoType.Bond_Double:
            out["double_bond_specified" if spec else "double_bond_unspecified"] += 1
    out["n_unspecified"] = out["tetrahedral_unspecified"] + out["double_bond_unspecified"]
    return out


def enumerate_stereo(smiles: str, cap: int) -> (List[str], bool):
    """Enumerate only unspecified centres (invertible N excluded). Returns (smiles list, truncated)."""
    mol = Chem.MolFromSmiles(smiles)
    opts = StereoEnumerationOptions(onlyUnassigned=True, unique=True, maxIsomers=max(256, 8 * cap),
                                    tryEmbedding=False)
    out = set()
    for m in EnumerateStereoisomers(mol, options=opts):
        for a in m.GetAtoms():
            if a.GetAtomicNum() == 7 and _invertible_n(m, a.GetIdx()):
                a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        out.add(Chem.MolToSmiles(m))
    isos = sorted(out)
    return isos[:cap], len(isos) > cap


# ═════════════════════════════════════════════════════════════════════════════
# 3. Tautomers
# ═════════════════════════════════════════════════════════════════════════════
def tautomer_report(mol, max_tautomers: int) -> dict:
    te = rdMolStandardize.TautomerEnumerator()
    te.SetMaxTautomers(int(max_tautomers))
    res = te.Enumerate(mol)
    given = _canon(mol)
    smis = sorted({_canon(t) for t in res})
    if given in smis:
        smis.remove(given)
    smis = [given] + smis
    canon = _canon(te.Canonicalize(mol))
    status = str(res.status).split(".")[-1]
    return {"n_tautomers": len(smis), "status": status,
            "truncated": status != "Completed", "given": given, "canonical": canon,
            "canonical_differs": canon != given, "tautomers": smis}


# ═════════════════════════════════════════════════════════════════════════════
# 4. Protonation (Dimorphite-DL)
# ═════════════════════════════════════════════════════════════════════════════
def protomers(parent_smiles: str, ph: float, cap: int) -> dict:
    """Plausible protonation states at pH (Dimorphite-DL, pKa precision 1.0).
    A state is accepted only if neutralising it reproduces the input parent exactly."""
    res = {"tool": "none", "ph": ph, "states": [parent_smiles], "n_plausible": 1,
           "rejected": 0, "warnings": []}
    if not DIMORPHITE_OK:
        res["warnings"].append("Dimorphite-DL unavailable: parent (neutral) structure used.")
        return res
    try:
        raw = _dimorphite_protonate(parent_smiles, ph_min=ph, ph_max=ph, precision=1.0,
                                    max_variants=max(cap, 8))
    except Exception as exc:                            # noqa: BLE001
        res["warnings"].append(f"Dimorphite-DL failed ({exc}): parent structure used.")
        return res
    parent_can = _canon(Chem.MolFromSmiles(parent_smiles))
    unc = rdMolStandardize.Uncharger(canonicalOrder=True)
    good, seen = [], set()
    for s in raw:
        m = Chem.MolFromSmiles(s) if s else None
        if m is None:
            res["rejected"] += 1
            continue
        if _canon(unc.uncharge(m)) != parent_can:
            res["rejected"] += 1
            continue
        c = _canon(m)
        if c not in seen:
            seen.add(c)
            good.append(c)
    if not good:
        res["warnings"].append("No valid protonation state returned: parent structure used.")
        return res
    res.update(tool="Dimorphite-DL", states=good, n_plausible=len(good))
    if res["rejected"]:
        res["warnings"].append(f"{res['rejected']} Dimorphite-DL output(s) rejected (connectivity changed or invalid).")
    return res


# ═════════════════════════════════════════════════════════════════════════════
# 5. 3D structure
# ═════════════════════════════════════════════════════════════════════════════
@dataclass
class Build3D:
    mol_embedded: Chem.Mol          # explicit H, after embedding, before minimisation
    mol: Chem.Mol                   # explicit H, minimised
    forcefield: str
    converged: bool
    energy: Optional[float]
    embed_mode: str
    warnings: List[str]


def build_3d(smiles: str, seed: int = 42, max_iters: int = 2000) -> Build3D:
    base = Chem.MolFromSmiles(smiles)
    if base is None:
        raise PrepError("Invalid SMILES at 3D generation.")
    mol = Chem.AddHs(base)
    warnings = []
    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed)
    mode = "ETKDGv3"
    if AllChem.EmbedMolecule(mol, params) == -1:
        params.useRandomCoords = True
        mode = "ETKDGv3+random-coords"
        warnings.append("Standard embedding failed; random-coordinate embedding used.")
        if AllChem.EmbedMolecule(mol, params) == -1:
            raise PrepError("3D embedding failed (ETKDGv3, also with random coordinates).")
    embedded = Chem.Mol(mol)
    props = AllChem.MMFFGetMoleculeProperties(mol)
    if props is not None:
        ff = AllChem.MMFFGetMoleculeForceField(mol, props)
        name = "MMFF94"
    else:
        if not AllChem.UFFHasAllMoleculeParams(mol):
            raise PrepError("Neither MMFF94 nor UFF has parameters for this molecule; 3D minimisation is not possible.")
        ff = AllChem.UFFGetMoleculeForceField(mol)
        if ff is None:
            raise PrepError("UFF force field could not be set up for this molecule.")
        name = "UFF"
        warnings.append("MMFF94 has no parameters for this molecule: UFF used.")
    rc = ff.Minimize(maxIts=int(max_iters))
    converged = rc == 0
    if not converged:
        warnings.append(f"{name} minimisation did not converge in {max_iters} iterations.")
    return Build3D(embedded, mol, name, converged, float(ff.CalcEnergy()), mode, warnings)


def stereo_preserved_in_3d(smiles: str, mol3d) -> dict:
    """Compare CIP labels of centres that were *specified* in the input with those perceived from 3D."""
    ref = Chem.MolFromSmiles(smiles)
    ref_dbl = {frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx())): str(b.GetStereo()) for b in ref.GetBonds()      # read before FindMolChiralCenters, which resets bond stereo
               if b.GetBondType() == Chem.BondType.DOUBLE and b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)}
    ref_labels = dict(Chem.FindMolChiralCenters(ref, includeUnassigned=False, useLegacyImplementation=False))
    if not ref_labels and not ref_dbl:
        return {"n_checked": 0, "n_mismatch": 0, "n_centres_checked": 0, "n_double_bonds_checked": 0}
    m = Chem.Mol(mol3d)
    Chem.AssignStereochemistryFrom3D(m)
    got_dbl_pre = {frozenset((bd.GetBeginAtomIdx(), bd.GetEndAtomIdx())): str(bd.GetStereo()) for bd in m.GetBonds() if bd.GetBondType() == Chem.BondType.DOUBLE}
    got = dict(Chem.FindMolChiralCenters(m, includeUnassigned=False, useLegacyImplementation=False))
    mismatch = [i for i, lab in ref_labels.items() if got.get(i) != lab]
    got_dbl = got_dbl_pre
    # heavy-atom indices are identical in `smiles` and in the hydrogen-added 3D molecule (hydrogens are appended after heavy atoms)
    dbl_mismatch = [k for k, lab in ref_dbl.items() if got_dbl.get(k) != lab]
    return {"n_checked": len(ref_labels) + len(ref_dbl), "n_mismatch": len(mismatch) + len(dbl_mismatch),
            "n_centres_checked": len(ref_labels), "n_double_bonds_checked": len(ref_dbl)}


def geometry_checks(mol3d) -> dict:
    """Gross-clash and aromatic-ring planarity checks on the minimised conformer."""
    conf = mol3d.GetConformer()
    xyz = np.array([list(conf.GetAtomPosition(i)) for i in range(mol3d.GetNumAtoms())])
    dm = Chem.GetDistanceMatrix(mol3d)
    d3 = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    iu = np.triu_indices(len(xyz), k=1)
    mask = dm[iu] >= 4                                   # atoms separated by >= 4 bonds
    min_d = float(d3[iu][mask].min()) if mask.any() else None   # None = not measurable (no atom pair >= 4 bonds apart)
    max_dev = None                                       # None = not measurable (no aromatic ring)
    for ring in mol3d.GetRingInfo().AtomRings():
        if all(mol3d.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            pts = xyz[list(ring)]
            pts = pts - pts.mean(axis=0)
            normal = np.linalg.svd(pts)[2][-1]
            max_dev = max(max_dev or 0.0, float(np.abs(pts @ normal).max()))
    return {"min_nonbonded_distance": None if min_d is None else round(min_d, 3),
            "max_aromatic_ring_deviation": None if max_dev is None else round(max_dev, 3)}


# ═════════════════════════════════════════════════════════════════════════════
# 6. PDBQT (Meeko) + validation by round trip
# ═════════════════════════════════════════════════════════════════════════════
def make_pdbqt(mol3d) -> (str, str):
    if not MEEKO_OK:
        return "", "Meeko is not installed"
    try:
        setups = MoleculePreparation().prepare(mol3d)
        text, ok, err = PDBQTWriterLegacy.write_string(setups[0])
        if not ok:
            return "", str(err) or "Meeko could not write PDBQT"
        return text.strip() + "\n", ""
    except Exception as exc:                            # noqa: BLE001
        return "", f"{type(exc).__name__}: {str(exc)[:200]}"


def _heavy_xyz(mol):
    h = Chem.RemoveHs(mol)
    c = h.GetConformer()
    return h, np.array([list(c.GetAtomPosition(i)) for i in range(h.GetNumAtoms())])


def validate_pdbqt(pdbqt: str, mol3d, expected_charge: int) -> dict:
    """Structural validation of a Meeko PDBQT file. Returns measured values; judging is done in qc.py."""
    out = {"parsed": False, "atom_types_ok": None, "unknown_types": [], "charge_sum": None,
           "expected_charge": expected_charge, "torsdof": None, "n_branch": None,
           "heavy_atoms_pdbqt": None, "heavy_atoms_expected": None,
           "roundtrip_smiles_match": None, "roundtrip_max_dev": None, "error": ""}
    lines = pdbqt.splitlines()
    atoms = [l for l in lines if l.startswith(("ATOM", "HETATM"))]
    types_all = [l[77:].strip() for l in atoms]
    # Meeko macrocycle handling (ring bond cut, pseudo-atoms CG0-CG3 / G0-G3 closing it for Vina)
    # CG0-CG3 are real carbons at the cut bond; G0-G3 are the glue pseudo-atoms
    pseudo = [t for t in types_all if re.fullmatch(r"G\d", t)]
    types = ["C" if re.fullmatch(r"CG\d", t) else t for t in types_all if not re.fullmatch(r"G\d", t)]
    charges = []
    for l in atoms:
        try:
            charges.append(float(l[70:76]))
        except ValueError:
            charges.append(float("nan"))
    out["n_macrocycle_pseudo_atoms"] = len(pseudo)
    out["unknown_types"] = sorted({t for t in types if t not in AD4_TYPES})
    out["atom_types_ok"] = not out["unknown_types"] and len(types) > 0
    out["charge_sum"] = round(float(np.nansum(charges)), 3) if charges else None
    out["n_branch"] = sum(1 for l in lines if l.startswith("BRANCH"))
    out["n_endbranch"] = sum(1 for l in lines if l.startswith("ENDBRANCH"))
    for l in lines:
        if l.startswith("TORSDOF"):
            out["torsdof"] = int(l.split()[1])
    out["heavy_atoms_pdbqt"] = sum(1 for t in types if t not in ("H", "HD"))
    out["heavy_atoms_expected"] = Chem.RemoveHs(mol3d).GetNumAtoms()
    if not MEEKO_OK:
        out["error"] = "Meeko unavailable for round-trip"
        return out
    try:
        pm = PDBQTMolecule(pdbqt, is_dlg=False, skip_typing=True)
        recon = RDKitMolCreate.from_pdbqt_mol(pm)[0]
        out["parsed"] = True
        rh, rxyz = _heavy_xyz(recon)
        ref_h, ref_xyz = _heavy_xyz(mol3d)
        out["roundtrip_smiles_match"] = Chem.MolToSmiles(rh) == Chem.MolToSmiles(ref_h)
        match = ref_h.GetSubstructMatch(rh) if rh.GetNumAtoms() == ref_h.GetNumAtoms() else ()
        if match:
            # exact coordinate agreement under the best symmetry mapping
            matches = ref_h.GetSubstructMatches(rh, uniquify=False, maxMatches=5000)
            best = min(float(np.abs(rxyz - ref_xyz[list(mt)]).max()) for mt in matches)
            out["roundtrip_max_dev"] = round(best, 4)
    except Exception as exc:                            # noqa: BLE001
        out["error"] = f"{type(exc).__name__}: {str(exc)[:160]}"
    return out


def rotatable_bonds_strict(mol) -> int:
    from rdkit.Chem import rdMolDescriptors
    return rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(mol))


# ═════════════════════════════════════════════════════════════════════════════
# Orchestration
# ═════════════════════════════════════════════════════════════════════════════
@dataclass
class PreparedState:
    index: int
    label: str
    smiles: str
    build: Build3D
    pdbqt: str
    pdbqt_error: str
    pdbqt_validation: dict
    stereo3d: dict
    geometry: dict
    net_charge: int


@dataclass
class PrepResult:
    options: PrepOptions
    std: StdResult
    tautomers: dict
    stereo: dict
    protonation: dict
    states: List[PreparedState]
    warnings: List[str]
    truncated_states: bool
    protonation_by_tautomer: dict = field(default_factory=dict)


def _n_specified(rep: dict) -> int:
    """Number of stereo elements with a defined configuration. A tautomer is rejected only if it has FEWER than the input (stereo erased);
    new, unspecified double bonds that a tautomer creates (e.g. C=N) are not an erasure and are reported by the stereo QC."""
    return int(rep["tetrahedral_specified"]) + int(rep["double_bond_specified"])


def prepare_ligand(smiles: str, options: Optional[PrepOptions] = None) -> PrepResult:
    opt = (options or PrepOptions()).validate()
    std, parent = standardize(smiles)
    if std.unsupported_elements:
        raise PrepError("Unsupported element(s) for AutoDock atom typing: "
                        + ", ".join(std.unsupported_elements))
    warnings: List[str] = []
    if std.removed_fragments:
        warnings.append(f"{len(std.removed_fragments)} fragment(s) removed (counter-ion/co-component): "
                        + ", ".join(std.removed_fragments))

    taut = tautomer_report(parent, opt.max_tautomers)
    if taut["truncated"]:
        warnings.append(f"Tautomer enumeration stopped early ({taut['status']}); list is incomplete.")

    # tautomer policy -> list of (label, smiles)
    parent_smi = std.parent_smiles
    base_st = stereo_report(parent)
    if opt.tautomer == "as_given":
        taut_states = [("as-given", parent_smi)]
    elif opt.tautomer == "canonical":
        if taut["canonical_differs"]:
            cm = Chem.MolFromSmiles(taut["canonical"])
            if _n_specified(stereo_report(cm)) < _n_specified(base_st):
                warnings.append("RDKit canonical tautomer would erase specified stereochemistry: input tautomer kept.")
                taut_states = [("as-given", parent_smi)]
            else:
                taut_states = [("canonical-tautomer", taut["canonical"])]
        else:
            taut_states = [("as-given(=canonical)", parent_smi)]
    else:
        taut_states = [(f"tautomer-{i + 1}", s) for i, s in enumerate(taut["tautomers"])]
        # enumerated tautomers may lose stereo; keep those that do not
        keep = []
        for lab, s in taut_states:
            if _n_specified(stereo_report(Chem.MolFromSmiles(s))) < _n_specified(base_st):
                warnings.append(f"{lab} dropped: enumeration erased specified stereochemistry.")
            else:
                keep.append((lab, s))
        taut_states = keep or [("as-given", parent_smi)]

    # protonation + stereo expansion
    prot_info = None
    prot_by = {}
    expanded = []
    for tlab, tsmi in taut_states:
        pr = protomers(tsmi, opt.ph, opt.max_states)
        prot_by[tlab] = pr
        if prot_info is None:
            prot_info = pr                              # report the first tautomer's protonation
        for w in pr["warnings"]:
            if w not in warnings:
                warnings.append(w)
        plaus = pr["states"] if opt.protomer == "enumerate" else pr["states"][:1]
        for p_i, psmi in enumerate(plaus):
            plab = f"{tlab}|pH{opt.ph:g}-state{p_i + 1}" if pr["n_plausible"] > 1 else f"{tlab}|pH{opt.ph:g}"
            if opt.stereo == "enumerate" and stereo_report(Chem.MolFromSmiles(psmi))["n_unspecified"]:
                isos, trunc = enumerate_stereo(psmi, opt.max_states)
                if trunc:
                    warnings.append("Stereoisomer enumeration truncated at max_states.")
                for k, s in enumerate(isos):
                    expanded.append((f"{plab}|stereo{k + 1}", s))
            else:
                expanded.append((plab, psmi))
    truncated = len(expanded) > opt.max_states
    if truncated:
        warnings.append(f"{len(expanded)} states generated; only the first {opt.max_states} were prepared.")
    expanded = expanded[: opt.max_states]
    if len(expanded) > 1 and opt.stereo == "report":
        pass

    states = []
    for i, (lab, smi) in enumerate(expanded, start=1):
        b = build_3d(smi, seed=opt.seed, max_iters=opt.ff_max_iters)
        charge = Chem.GetFormalCharge(Chem.MolFromSmiles(smi))
        pdbqt, perr = make_pdbqt(b.mol)
        val = validate_pdbqt(pdbqt, b.mol, charge) if pdbqt else {"error": perr, "parsed": False}
        states.append(PreparedState(i, lab, smi, b, pdbqt, perr, val,
                                    stereo_preserved_in_3d(smi, b.mol), geometry_checks(b.mol), charge))
    return PrepResult(opt, std, taut, base_st, prot_info or {}, states, warnings, truncated, prot_by)
