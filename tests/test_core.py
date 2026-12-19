"""Tests use real, named drug molecules and the real crystal ligands shipped in benchmarks/data. No synthetic data."""
import os
import pytest
from rdkit import Chem
from ligprep import core
from ligprep.pipeline import prepare_smiles_report

IMATINIB = "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"
MESYLATE = IMATINIB + ".CS(=O)(=O)O"
NICOTINE = "CN1CCC[C@H]1c1cccnc1"
IBUPROFEN = "CC(C)Cc1ccc(C(C)C(=O)O)cc1"
P59 = "O=C1c2ccccc2N[C@@H](c2ccccc2F)N1c1ccccc1"
DATA = os.path.join(os.path.dirname(__file__), "..", "benchmarks", "data")


def test_salt_removed_and_parent_equals_free_base():
    std, mol = core.standardize(MESYLATE)
    assert std.n_fragments_in == 2 and std.removed_fragments
    assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(Chem.MolFromSmiles(IMATINIB))


def test_no_carbon_input_rejected():
    with pytest.raises(core.PrepError):
        core.standardize("[Na+].[Cl-]")


def test_invalid_smiles_rejected():
    with pytest.raises(core.PrepError):
        core.standardize("not_a_smiles")


def test_carboxylic_acid_deprotonated_at_ph74():
    r = core.prepare_ligand(IBUPROFEN)
    assert r.states[0].net_charge == -1


def test_imatinib_enumerates_multiple_protomers_with_neutral_parent():
    r = core.prepare_ligand(IMATINIB, core.PrepOptions(protomer="enumerate"))
    assert len(r.states) >= 2 and r.protonation["n_plausible"] >= 2
    assert all(s.pdbqt_validation["roundtrip_smiles_match"] for s in r.states)


def test_stereo_specified_is_preserved_in_3d():
    r = core.prepare_ligand(NICOTINE)
    s = r.states[0]
    assert s.stereo3d["n_checked"] == 1 and s.stereo3d["n_mismatch"] == 0


def test_stereo_unspecified_reported_and_enumerated():
    flat = "O=C1c2ccccc2NC(c2ccccc2F)N1c1ccccc1"
    assert core.prepare_ligand(flat).stereo["n_unspecified"] == 1
    r = core.prepare_ligand(flat, core.PrepOptions(stereo="enumerate"))
    assert len(r.states) == 2
    assert {s.smiles for s in r.states} == {P59, "O=C1c2ccccc2N[C@H](c2ccccc2F)N1c1ccccc1"}


def test_protonated_amine_nitrogen_not_treated_as_stereocentre():
    r = core.prepare_ligand(NICOTINE, core.PrepOptions(stereo="enumerate"))
    assert len(r.states) == 1


def test_determinism():
    a = core.prepare_ligand(MESYLATE).states[0].pdbqt
    b = core.prepare_ligand(MESYLATE).states[0].pdbqt
    assert a == b


def test_input_order_invariance_of_state_smiles():
    m = Chem.MolFromSmiles(IMATINIB)
    idx = list(range(m.GetNumAtoms()))[::-1]
    shuffled = Chem.MolToSmiles(Chem.RenumberAtoms(m, idx), canonical=False)
    a = {s.smiles for s in core.prepare_ligand(IMATINIB, core.PrepOptions(protomer="enumerate")).states}
    b = {s.smiles for s in core.prepare_ligand(shuffled, core.PrepOptions(protomer="enumerate")).states}
    assert a == b


def test_pdbqt_validation_fields():
    v = core.prepare_ligand(IMATINIB).states[0].pdbqt_validation
    assert v["parsed"] and v["atom_types_ok"] and v["torsdof"] == v["n_branch"]
    assert v["heavy_atoms_pdbqt"] == v["heavy_atoms_expected"] and v["roundtrip_max_dev"] < 0.01


def test_unsupported_element_flagged():
    std, _ = core.standardize("CC[Se]C")
    assert std.unsupported_elements


def test_real_crystal_ligand_roundtrip():
    sdf = os.path.join(DATA, "rcsb", "2HYY_STI", "reference_ligand.sdf")
    m = Chem.RemoveHs(Chem.MolFromMolFile(sdf, removeHs=False))
    r = core.prepare_ligand(Chem.MolToSmiles(m))
    assert r.states and r.states[0].pdbqt


def test_report_has_no_score_or_prediction_fields():
    rep = prepare_smiles_report(IMATINIB)
    blob = str(rep.keys()).lower()
    for bad in ("score", "ml_", "admet", "radar", "readiness", "vina", "binder", "probability"):
        assert bad not in blob
    assert rep["descriptors"]["MW"] == pytest.approx(493.62, abs=0.05)


def test_qc_statuses_for_salt_input():
    rep = prepare_smiles_report(MESYLATE)
    frag = next(c for c in rep["molecule_qc"] if c["id"] == "fragments")
    assert frag["status"] == "warn"


def test_macrocycle_pdbqt_qc_has_no_false_failures():
    """Real macrocyclic inhibitor taken from the AutoDock-Vina macrocycle example (its source PDB entry is not identified; the test
    only checks that Meeko's macrocycle glue pseudo-atoms do not trigger false QC failures)."""
    smi = "CCCCNC(=O)[C@H](C)C[C@H](O)[C@@H]1C[C@H](C)CCCCCN(CC)C(=O)c2cc(OCC)cc(c2)C(=O)N1"
    rep = prepare_smiles_report(smi)
    st = rep["states"][0]
    assert st["qc_summary"]["fail"] == 0
    assert any(c["id"] == "torsions" and c["status"] == "pass" for c in st["qc"])


def test_not_assessed_instead_of_silent_pass():
    """A molecule without aromatic rings has nothing to measure for ring planarity: the indicator must be NOT_ASSESSED, not PASS."""
    rep = prepare_smiles_report("CCCCCCO")
    planar = next(c for c in rep["states"][0]["qc"] if c["id"] == "planar")
    assert planar["status"] == "not_assessed"


def test_protonation_reported_for_every_tautomer():
    r = core.prepare_ligand(IMATINIB, core.PrepOptions(tautomer="enumerate", protomer="enumerate", max_states=8))
    assert len(r.protonation_by_tautomer) == len({s.label.split("|")[0] for s in r.states}) or len(r.protonation_by_tautomer) >= 2


def test_state_provenance_check_present():
    rep = prepare_smiles_report(IMATINIB)
    assert any(c["id"] == "provenance" for c in rep["states"][0]["qc"])


def test_tautomer_enumeration_really_enumerates():
    """Regression: An earlier implementation dropped every extra tautomer of imatinib because new unspecified C=N geometry was mistaken for erased stereochemistry."""
    r = core.prepare_ligand(IMATINIB, core.PrepOptions(tautomer="enumerate"))
    assert len(r.states) >= 3, [s.label for s in r.states]
    assert len({s.smiles for s in r.states}) == len(r.states)


def test_double_bond_stereo_checked_in_3d():
    """(E)-cinnamic acid and (Z)-cinnamic acid (real compounds): the specified C=C geometry must be verified, and an inverted geometry detected."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    for smi, other in (("OC(=O)/C=C/c1ccccc1", "OC(=O)/C=C\\c1ccccc1"), ("OC(=O)/C=C\\c1ccccc1", "OC(=O)/C=C/c1ccccc1")):
        m = Chem.AddHs(Chem.MolFromSmiles(smi)); assert AllChem.EmbedMolecule(m, randomSeed=7) == 0
        ok = core.stereo_preserved_in_3d(smi, m)
        assert ok["n_double_bonds_checked"] == 1 and ok["n_mismatch"] == 0
        bad = core.stereo_preserved_in_3d(other, m)          # the 3D model has the opposite geometry
        assert bad["n_mismatch"] == 1

