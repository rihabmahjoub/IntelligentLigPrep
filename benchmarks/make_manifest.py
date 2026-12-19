#!/usr/bin/env python3
"""benchmark_manifest.csv: one row per ligand case, every field read from the entry's own mmCIF or from the local preparation log."""
import csv, json, os
import gemmi
HERE = os.path.dirname(os.path.abspath(__file__))
rows = []
for e in csv.DictReader(open(os.path.join(HERE, "rcsb_entries.csv"))):
    cid = e["complex_id"]; info = json.load(open(os.path.join(HERE, "data", "rcsb", cid, "info.json")))
    blk = gemmi.cif.read(os.path.join(HERE, "data", "rcsb_cif", f"{e['pdb_id']}.cif")).sole_block(); st = gemmi.make_structure_from_block(blk); st.setup_entities()
    lig = next(r for c in st[0] if c.name == e["ligand_chain"] for r in c if r.name == e["ligand_resname"] and r.seqid.num == int(e["ligand_seqid"]))
    rec = next((c for c in st[0] if c.name == e["receptor_chains"].split(";")[0] and c[0].het_flag == "A"), None)
    m = info["entry_metadata"]; idn = info["ligand_identity"]
    rows.append({
        "complex_id": cid, "pdb_id": e["pdb_id"], "title": m["title"], "target": e["target"], "target_family": e["target_family"],
        "uniprot": ";".join(u["acc"] for u in m["uniprot"]), "polymer_entities": ";".join(f"{x['name']}({x['n_seqres']} res)" for x in m["polymer_entities"]),
        "receptor_chains_used_auth": e["receptor_chains"], "receptor_residue_range": e["receptor_residue_range"] or "whole chain",
        "ligand_code": e["ligand_resname"], "ligand_name_from_cif": idn["ccd_name"], "ligand_formula_from_cif": idn["ccd_formula"],
        "ligand_auth_asym": e["ligand_chain"], "ligand_label_asym": lig.subchain, "ligand_auth_seq": e["ligand_seqid"],
        "resolution_A": info["resolution"], "method": m["method"], "deposited": m["deposited"], "r_free": m["r_free"], "space_group": m["space_group"],
        "ligand_heavy_atoms_in_entry": idn["heavy_atoms_in_entry"], "ligand_heavy_atoms_expected_from_cif_formula": idn["heavy_atoms_expected"],
        "ligand_composition_matches_cif_formula": idn["heavy_atom_composition_match"], "ligand_altlocs": "none" if info["ligand_altlocs"] in ("\x00", "") else info["ligand_altlocs"],
        "ligand_mean_occupancy": info["ligand_mean_occupancy"], "ligand_covalently_bound": bool(m["covalent_links_to_ligand"]),
        "max_ligand_bond_length_deviation_A": idn["max_bond_length_deviation_from_covalent_radii_A"],
        "sequence_differences_in_entity": len(m["seq_differences"]), "receptor_atoms_rebuilt_by_pdbfixer": info["missing_heavy_atoms_rebuilt"],
        "internal_gaps_not_built": info["internal_gaps_not_built"], "receptor_residues_dropped_unparseable": len(info["residues_dropped"]),
        "other_chain_contact_atoms_excluded_4.5A": json.dumps(info["other_chain_contacts_excluded_atoms_4p5A"]),
        "symmetry_mate_contact_atoms_excluded_4.5A": info["symmetry_mate_contacts_excluded_atoms_4p5A"], "box_edge_A": info["box"],
        "role": e["role"], "benchmark_unit": "ligand case (not independent of the other ligand of the same entry)" if e["pdb_id"] == "5X72" else "one PDB entry, one ligand case",
        "note": e["note"], "rcsb_url": f"https://www.rcsb.org/structure/{e['pdb_id']}"})
with open(os.path.join(HERE, "benchmark_manifest.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print(len(rows), "rows")
