"""Reconstruct the archived chain-A charge fields and apply their boundary rule to the oxidized wet site."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from openmm import app, unit
from openmm.app.internal.amber_file_parser import PrmtopLoader

GATES = Path(__file__).resolve().parents[2]
CLUSTER = GATES / "20261108/phase-03-sod3/metal-cluster"
CASES = {"reference": "SOD3_reference", "control": "SOD3_N180A_R186A_mature"}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def select_field(site, coords, box, residues, charges, excluded):
    qm = np.array(site["final_xyz_A"])
    center = qm[site["labels"].index("226.ZN")]
    offsets = coords - center
    offsets -= box * np.rint(offsets / box)
    in_shell = np.linalg.norm(offsets, axis=1) < 12.0
    whole = np.setdiff1d(np.unique(residues[in_shell]), excluded)
    indices = np.flatnonzero(np.isin(residues, whole))
    xyz = center + offsets[indices]
    distances = np.linalg.norm(xyz[:, None, :] - qm, axis=2).min(axis=1)
    rejected = np.unique(residues[indices[distances < 2.5]])
    keep = ~np.isin(residues[indices], rejected)
    return {"amber_index": indices[keep] + 1, "residue_index": residues[indices[keep]],
            "xyz_A": xyz[keep], "charge_e": charges[indices[keep]], "rejected_boundary_residues": rejected}


def closest(field, site):
    pairs = np.linalg.norm(field["xyz_A"][:, None, :] - np.asarray(site["final_xyz_A"]), axis=2)
    distances, qm_index = pairs.min(axis=1), pairs.argmin(axis=1)
    i = int(np.argmin(distances))
    return {"distance_A": float(distances[i]), "qm_atom": site["labels"][qm_index[i]],
            "mm_amber_index": int(field["amber_index"][i]), "mm_residue_index": int(field["residue_index"][i]),
            "residues_inside_boundary": np.unique(field["residue_index"][distances < 2.5]).tolist()}


def prepare(panel, case, destination):
    name = CASES[case]
    source = panel / name
    old = CLUSTER / "environment" / (case + "-field.npz")
    require(sha(old) == read(old.with_name("field-" + case + ".json"))["field_sha256"], "archived field differs")
    release = read(GATES / "20261124/phase-05-recovery/local-closeout.json")["sod3_static"]["cases"][name]
    for filename in ("system.prmtop", "system.inpcrd"):
        require(sha(source / filename) == release["files_sha256"][filename], "Amber parent digest differs")
    atom_table = source / "solute-atoms.tsv"
    relaxation = read(CLUSTER.parent / "solvated-panel/solvent-relaxation.json")
    require(sha(atom_table) == relaxation[name]["input_sha256"][atom_table.name], "solute atom mapping differs")
    with atom_table.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    topology = PrmtopLoader(str(source / "system.prmtop"))
    restart = app.AmberInpcrdFile(str(source / "system.inpcrd"))
    coords = restart.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    box = np.array(restart.getBoxVectors().value_in_unit(unit.angstrom))
    require(np.array_equal(box, np.diag(box.diagonal())) and np.all(box.diagonal() > 24), "unsupported cell")
    charges = np.asarray(topology.getCharges())
    residues = np.array([topology.getResidueNumber(i) for i in range(len(charges))])
    require(coords.shape == (len(charges), 3) and np.isfinite(coords).all() and np.isfinite(charges).all(),
            "invalid Amber coordinates or charges")
    dry = CLUSTER / "results/reduced-dry-crystal.json"
    wet = CLUSTER / "results/oxidized-wet-crystal.json"
    require(sha(wet) == read(GATES / "20261126/phase-07-qualification/sod3-zinc-decision.json")
            ["oxidized_feasibility"]["source_sha256"], "oxidized site differs from feasibility decision")
    site = read(wet)
    qm_ids = {label.split(".")[0] for label in site["labels"]}
    excluded = np.unique([residues[int(r["amber_index"]) - 1] for r in rows
                          if r["chain"] == "A" and r["mature_or_hetero"] in qm_ids])
    parent = (coords, box.diagonal(), residues, charges, excluded)
    baseline = select_field(read(dry), *parent)
    with np.load(old, allow_pickle=False) as archive:
        require(str(archive["construct"]) == name and all(np.array_equal(archive[key], value)
                for key, value in baseline.items()), "original reduced-field replay differs")
    revised = select_field(site, *parent)
    contact = closest(revised, site)
    require(not contact["residues_inside_boundary"], "revised field violates the geometry boundary")
    output = destination / (case + "-oxidized-field.npz")
    with output.open("xb") as stream:
        np.savez_compressed(stream, **revised, geometry_sha256=sha(wet), construct=name,
                            topology_sha256=release["files_sha256"]["system.prmtop"],
                            coordinates_sha256=release["files_sha256"]["system.inpcrd"])
    return {"construct": name, "original_geometry_sha256": sha(dry), "geometry_sha256": sha(wet),
            "archived_field_sha256": sha(old), "original_field_arrays_reproduced": True,
            "original_atoms": len(baseline["amber_index"]), "revised_atoms": len(revised["amber_index"]),
            "old_field_on_oxidized_geometry": closest(baseline, site), "revised_field_on_oxidized_geometry": contact,
            "removed_residue_indices": np.setdiff1d(baseline["residue_index"], revised["residue_index"]).tolist(),
            "added_residue_indices": np.setdiff1d(revised["residue_index"], baseline["residue_index"]).tolist(),
            "revised_field_sha256": sha(output), "parent_topology_sha256": release["files_sha256"]["system.prmtop"],
            "parent_coordinates_sha256": release["files_sha256"]["system.inpcrd"], "atom_map_sha256": sha(atom_table)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("destination", type=Path, help="new directory for the two reconstructed fields")
    args = parser.parse_args()
    args.destination.mkdir()
    results = [prepare(args.panel, case, args.destination) for case in CASES]
    print(json.dumps({"scope": "field geometry feasibility using reduced-parent charges; no study release",
                      "cases": results}, indent=2, allow_nan=False))
