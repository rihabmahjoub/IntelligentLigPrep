"""Ligand-preparation arms compared in the benchmark. Each returns (states, info):
states = list of (label, pdbqt_text); info = dict(runtime_s, error, n_states, notes)."""
from __future__ import annotations
import os, subprocess, sys, tempfile, time, glob, shutil
from rdkit import Chem
from rdkit.Chem import AllChem
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from meeko import MoleculePreparation, PDBQTWriterLegacy


def _meeko(mol_h) -> str:
    ms = MoleculePreparation().prepare(mol_h)
    txt, ok, err = PDBQTWriterLegacy.write_string(ms[0])
    if not ok:
        raise RuntimeError(f"Meeko: {err}")
    return txt


ILP_MODES = {   # name -> PrepOptions overrides. Every enumeration arm enumerates only what its name says.
    "default":   dict(),
    "protomer":  dict(protomer="enumerate"),
    "tautomer":  dict(tautomer="enumerate"),
    "stereo":    dict(stereo="enumerate"),
    "combined":  dict(tautomer="enumerate", protomer="enumerate", stereo="enumerate"),
}


def arm_ilp(smiles, seed, mode, max_states=8):
    from ligprep import core
    t = time.time()
    opt = core.PrepOptions(seed=seed, max_states=max_states, **ILP_MODES[mode])
    try:
        res = core.prepare_ligand(smiles, opt)
        st = [(s.label.replace('|', '_'), s.pdbqt) for s in res.states if s.pdbqt]
        err = "" if st else "no PDBQT produced"
        note = "; ".join(res.warnings)[:300] + (" [TRUNCATED at max_states]" if res.truncated_states else "")
        return st, dict(runtime_s=time.time() - t, error=err, n_states=len(st), notes=note, truncated=int(res.truncated_states))
    except Exception as e:                         # noqa: BLE001
        return [], dict(runtime_s=time.time() - t, error=f"{type(e).__name__}: {e}"[:300], n_states=0, notes="", truncated=0)


def arm_naive(smiles, seed):
    """RDKit + Meeko with no standardisation, no protonation, no stereo handling."""
    t = time.time()
    try:
        m = Chem.AddHs(Chem.MolFromSmiles(smiles))
        if AllChem.EmbedMolecule(m, randomSeed=seed) != 0:
            raise RuntimeError("embedding failed")
        AllChem.MMFFOptimizeMolecule(m, maxIters=2000)
        return [("naive", _meeko(m))], dict(runtime_s=time.time() - t, error="", n_states=1, notes=f"fragments={len(Chem.GetMolFrags(m))}")
    except Exception as e:                         # noqa: BLE001
        return [], dict(runtime_s=time.time() - t, error=f"{type(e).__name__}: {e}"[:300], n_states=0, notes="")


def arm_obabel(smiles, seed):
    t = time.time()
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "o.pdbqt")
        try:
            r = subprocess.run(["obabel", f"-:{smiles}", "-O", out, "--gen3d", "-p", "7.4"], capture_output=True, text=True, timeout=300)
            txt = open(out).read() if os.path.exists(out) else ""
            if "ATOM" not in txt:
                raise RuntimeError("obabel produced no atoms: " + r.stderr[-150:])
            return [("obabel", txt)], dict(runtime_s=time.time() - t, error="", n_states=1, notes=f"molecules_in_file={txt.count('REMARK  Name')}")
        except Exception as e:                     # noqa: BLE001
            return [], dict(runtime_s=time.time() - t, error=f"{type(e).__name__}: {e}"[:300], n_states=0, notes="")


def arm_gypsum(smiles, seed, max_variants=8):
    t = time.time()
    with tempfile.TemporaryDirectory() as d:
        smi = os.path.join(d, "in.smi")
        open(smi, "w").write(f"{smiles}\tlig\n")
        try:
            r = subprocess.run([sys.executable, "-m", "gypsum_dl", "-s", smi, "-o", d, "--job_manager", "serial", "--num_processors", "1",
                                "--max_variants_per_compound", str(max_variants), "--min_ph", "7.4", "--max_ph", "7.4",
                                "--random_seed", str(seed)], capture_output=True, text=True, timeout=1800)
            sdf = os.path.join(d, "gypsum_dl_success.sdf")
            if not os.path.exists(sdf):
                raise RuntimeError("gypsum_dl wrote no output: " + (r.stdout + r.stderr)[-200:])
            states = []
            for i, m in enumerate(Chem.SDMolSupplier(sdf, removeHs=False)):
                if m is None:
                    continue
                try:
                    states.append((f"gypsum{i + 1}", _meeko(m)))
                except Exception:                  # noqa: BLE001
                    pass
            if not states:
                raise RuntimeError("no gypsum variant could be converted to PDBQT")
            return states, dict(runtime_s=time.time() - t, error="", n_states=len(states), notes="")
        except Exception as e:                     # noqa: BLE001
            return [], dict(runtime_s=time.time() - t, error=f"{type(e).__name__}: {e}"[:300], n_states=0, notes="")


def arm_crystal(mol_h_crystal):
    t = time.time()
    try:
        if any(a.GetTotalNumHs() - sum(1 for n in a.GetNeighbors() if n.GetAtomicNum() == 1) > 0 for a in mol_h_crystal.GetAtoms()):
            mol_h_crystal = Chem.AddHs(mol_h_crystal, addCoords=True)   # SDF without explicit H: add them on the crystal heavy atoms
        return [("crystal", _meeko(mol_h_crystal))], dict(runtime_s=time.time() - t, error="", n_states=1, notes="")
    except Exception as e:                         # noqa: BLE001
        return [], dict(runtime_s=time.time() - t, error=f"{type(e).__name__}: {e}"[:300], n_states=0, notes="")
