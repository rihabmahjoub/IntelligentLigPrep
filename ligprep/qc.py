"""ligprep.qc — structural quality-control indicators.

Every indicator is a measurement or a rule applied to the prepared structure; there is no score,
no weighting and no prediction. Status values: pass | warn | fail | info | not_assessed (the quantity could not be measured; never reported as a pass).
"""
from __future__ import annotations
from typing import List, Optional
from rdkit import Chem
from . import core


def _c(group, cid, label, status, value, detail=""):
    return {"group": group, "id": cid, "label": label, "status": status, "value": value, "detail": detail}


def molecule_checks(res: "core.PrepResult", chembl_mw: Optional[float] = None, parent_mw: Optional[float] = None) -> List[dict]:
    s, t, st, pr, o = res.std, res.tautomers, res.stereo, res.protonation, res.options
    G1, G2 = "Input and standardisation", "Chemical state"
    out = [
        _c(G1, "parse", "Input parsed and sanitised", "pass", "RDKit sanitisation OK"),
        _c(G1, "fragments", "Single component in input",
           "pass" if s.n_fragments_in == 1 else "warn", f"{s.n_fragments_in} component(s)",
           ("removed: " + ", ".join(s.removed_fragments)) if s.removed_fragments else ""),
        _c(G1, "neutral", "Charges neutralised in parent", "info",
           "changed" if s.neutralised else "no change needed", f"net formal charge of parent = {s.net_charge}"),
        _c(G1, "elements", "All elements have AutoDock atom types", "pass", "supported"),
    ]
    if chembl_mw is not None and parent_mw is not None:
        ok = abs(float(chembl_mw) - parent_mw) <= 0.1
        out.append(_c(G1, "identity", "Parent MW agrees with ChEMBL (mw_freebase)", "pass" if ok else "warn",
                      f"{parent_mw:.2f} vs {float(chembl_mw):.2f}", "" if ok else "structure may not correspond to the record"))
    # tautomers
    if t["n_tautomers"] == 1:
        out.append(_c(G2, "tautomer", "Tautomeric state unambiguous", "pass", "1 tautomer found"))
    else:
        if o.tautomer == "as_given":
            status, det = "warn", f"input tautomer used; {t['n_tautomers']} RDKit tautomers exist (canonical {'differs' if t['canonical_differs'] else 'equals input'})"
        elif o.tautomer == "canonical":
            status, det = "info", "RDKit canonical tautomer used (a scoring-based choice, not a pH-7.4 prediction)"
        else:
            status, det = "info", "all enumerated tautomers prepared (up to max_states)"
        if t["truncated"]:
            status, det = "warn", det + f"; enumeration incomplete ({t['status']})"
        out.append(_c(G2, "tautomer", "Tautomeric state", status, f"{t['n_tautomers']} tautomers", det))
    # protonation (reported for every tautomer that is prepared, not only the first)
    pbt = getattr(res, "protonation_by_tautomer", None) or {}
    if pr.get("tool") != "Dimorphite-DL":
        out.append(_c(G2, "protonation", f"Protonation at pH {o.ph:g}", "warn", "not performed", "; ".join(pr.get("warnings", []))))
    else:
        counts = {k: v["n_plausible"] for k, v in pbt.items()} or {"parent": pr["n_plausible"]}
        multi = any(n > 1 for n in counts.values())
        val = ", ".join(f"{k}: {n}" for k, n in counts.items()) if len(counts) > 1 else f"{pr['n_plausible']} plausible state(s) (Dimorphite-DL)"
        if not multi:
            out.append(_c(G2, "protonation", f"Protonation at pH {o.ph:g}", "pass", val))
        else:
            out.append(_c(G2, "protonation", f"Protonation at pH {o.ph:g}", "warn" if o.protomer == "first" else "info", val,
                          "first state of each tautomer prepared; use protomer=enumerate to prepare all" if o.protomer == "first"
                          else "all plausible states of each prepared tautomer were prepared (up to max_states)"))
    # stereo
    if st["n_unspecified"] == 0:
        out.append(_c(G2, "stereo", "Stereochemistry fully specified", "pass",
                      f"{st['tetrahedral_specified']} tetrahedral, {st['double_bond_specified']} double-bond"))
    else:
        det = (f"{st['tetrahedral_unspecified']} tetrahedral and {st['double_bond_unspecified']} double-bond centre(s) unspecified")
        if o.stereo == "enumerate":
            out.append(_c(G2, "stereo", "Stereochemistry", "info", "unspecified centres enumerated", det))
        else:
            out.append(_c(G2, "stereo", "Stereochemistry", "warn", "unspecified centres",
                          det + "; the 3D model has an arbitrary configuration there"))
    if res.truncated_states:
        out.append(_c(G2, "states", "All states prepared", "warn", "truncated", f"limited to max_states = {o.max_states}"))
    return out


def state_checks(sv: "core.PreparedState") -> List[dict]:
    b, v = sv.build, sv.pdbqt_validation
    G3, G4 = "3D structure", "PDBQT file"
    out = [
        _c("State", "provenance", "State provenance", "info", sv.label, f"SMILES {sv.smiles}; formal charge {sv.net_charge:+d}"),
        _c(G3, "embed", "3D embedding", "pass" if b.embed_mode == "ETKDGv3" else "warn", b.embed_mode),
        _c(G3, "ff", "Force-field minimisation",
           "fail" if not (b.energy == b.energy and abs(b.energy) != float("inf")) else ("pass" if (b.forcefield == "MMFF94" and b.converged) else "warn"),
           f"{b.forcefield}, {'converged' if b.converged else 'not converged'}, E = {b.energy:.1f} kcal/mol"),
    ]
    s3 = sv.stereo3d
    out.append(_c(G3, "stereo3d", "Specified stereochemistry retained in 3D",
                  "info" if s3["n_checked"] == 0 else ("pass" if s3["n_mismatch"] == 0 else "fail"),
                  "no specified tetrahedral centres" if s3["n_checked"] == 0 else f"{s3['n_checked'] - s3['n_mismatch']}/{s3['n_checked']} centres"))
    g = sv.geometry
    md = g["min_nonbonded_distance"]
    if md is None:
        out.append(_c(G3, "clash", "No gross intramolecular clashes", "not_assessed", "no atom pair ≥4 bonds apart", "molecule too small for this check"))
    else:
        out.append(_c(G3, "clash", "No gross intramolecular clashes",
                      "fail" if md < 1.2 else ("warn" if md < 1.5 else "pass"),
                      f"min distance between atoms ≥4 bonds apart = {md:.2f} Å"))
    pdv = g["max_aromatic_ring_deviation"]
    if pdv is None:
        out.append(_c(G3, "planar", "Aromatic rings planar", "not_assessed", "no aromatic ring", "nothing to measure"))
    else:
        out.append(_c(G3, "planar", "Aromatic rings planar", "pass" if pdv <= 0.05 else "warn",
                      f"max deviation from ring plane = {pdv:.3f} Å"))
    if not sv.pdbqt:
        out.append(_c(G4, "pdbqt", "PDBQT written (Meeko)", "fail", "no file", sv.pdbqt_error))
        return out
    out.append(_c(G4, "pdbqt", "PDBQT written (Meeko)", "pass", "ok"))
    out.append(_c(G4, "types", "AutoDock atom types valid", "pass" if v.get("atom_types_ok") else "fail",
                  "all recognised" if v.get("atom_types_ok") else "unknown: " + ",".join(v.get("unknown_types", []))))
    dq = None if v.get("charge_sum") is None else abs(v["charge_sum"] - v["expected_charge"])
    out.append(_c(G4, "charge", "Sum of partial charges equals formal charge",
                  "pass" if (dq is not None and dq <= 0.05) else "warn",
                  f"sum = {v.get('charge_sum')}, formal = {v['expected_charge']}"))
    out.append(_c(G4, "heavy", "Heavy-atom count preserved",
                  "pass" if v.get("heavy_atoms_pdbqt") == v.get("heavy_atoms_expected") else "fail",
                  f"{v.get('heavy_atoms_pdbqt')} in PDBQT vs {v.get('heavy_atoms_expected')} in structure"))
    rot = core.rotatable_bonds_strict(sv.build.mol)
    npseudo = v.get("n_macrocycle_pseudo_atoms", 0)
    if npseudo:
        td_ok = (v.get("n_branch") == v.get("n_endbranch") and v.get("torsdof") is not None and v["torsdof"] <= v["n_branch"])
        td_val = f"TORSDOF = {v.get('torsdof')}, BRANCH/ENDBRANCH = {v.get('n_branch')}/{v.get('n_endbranch')}"
        td_det = (f"macrocycle: Meeko cut one ring bond and added {npseudo} pseudo-atoms (CG/G) for Vina; "
                  "TORSDOF is not expected to equal the number of BRANCH records")
    else:
        td_ok = v.get("torsdof") is not None and v.get("torsdof") == v.get("n_branch")
        td_val = f"TORSDOF = {v.get('torsdof')}, branches = {v.get('n_branch')}"
        td_det = f"RDKit strict rotatable bonds = {rot} (definitions differ; Meeko also frees non-strict bonds such as some amide/ring-attached bonds)"
    out.append(_c(G4, "torsions", "Torsion tree consistent", "pass" if td_ok else "fail", td_val, td_det))
    rt = v.get("roundtrip_smiles_match") is True and v.get("roundtrip_max_dev") is not None and v["roundtrip_max_dev"] <= 0.01
    out.append(_c(G4, "roundtrip", "PDBQT reproduces the prepared molecule (round trip)",
                  "pass" if rt else "fail",
                  f"graph/stereo match = {v.get('roundtrip_smiles_match')}, max coordinate deviation = {v.get('roundtrip_max_dev')} Å",
                  v.get("error", "")))
    return out


def summarise(checks: List[dict]) -> dict:
    s = {"pass": 0, "warn": 0, "fail": 0, "info": 0, "not_assessed": 0}
    for c in checks:
        s[c["status"]] += 1
    return s
