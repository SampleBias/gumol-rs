"""Measure the prepared bilayer and receptor on the same atom mapping in each frame."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile

import numpy as np
from openmm import app, unit

from check_cxcr4_trials import CONDITIONED, CONSTRAINTS, inputs, require
from phase2_membrane_structure_diagnostic import circular_mean, measure, split_leaflets


def mapping(point, topology):
    construct = point["label"]
    variant = construct.removeprefix("CXCR4_").split("-")[0]
    with tarfile.open(CONDITIONED.parent / f"{variant}.tar.xz", "r:xz") as archive:
        build = json.load(archive.extractfile(f"{construct}/build.json"))
        selection = archive.extractfile(f"{construct}/tm-amber-indices.txt").read()
    pin = hashlib.sha256(selection).hexdigest()
    require(build["label"] == construct and pin == build["files_sha256"]["tm-amber-indices.txt"]
            and point["topology_sha256"] == build["files_sha256"]["system.prmtop"], "selection model differs")
    tm = np.array([int(n) - 1 for n in selection.split()])
    atoms = list(topology.atoms())
    require(len(np.unique(tm)) == len(tm) == 592 and tm.min() >= 0 and tm.max() < len(atoms)
            and all(atoms[i].name in ("N", "CA", "C", "O") for i in tm), "invalid transmembrane selection")
    lipids = [{a.name: a.index for a in r.atoms()} for r in topology.residues() if r.name == "POP"]
    require(len(lipids) == 2 * build["lipids_per_leaflet"] == 426, "incomplete POPC bilayer")
    phosphorus = np.array([lipid["P"] for lipid in lipids])
    pairs = {f"C{chain}{site}": np.array([(lipid[f"C{chain}{site}"], lipid[f"H{site}{suffix}"]) for lipid in lipids])
             for chain, suffix in [(2, "R"), (3, "X")] for site in (4, 8, 12)}
    bonds = {tuple(sorted((a.index, b.index))) for a, b in topology.bonds()}
    require(all(tuple(sorted(pair)) in bonds for indices in pairs.values() for pair in indices),
            "mapped C-H atoms lack a topology bond")
    return tm, pin, phosphorus, pairs


def observables(q, box, tm, phosphorus, pairs, leaflets):
    values = measure(q, box, phosphorus, pairs, leaflets)
    z = box[2]
    a, b = (circular_mean(q[phosphorus[group], 2], z) for group in leaflets)
    midplane = a + ((b - a + z/2) % z - z/2) / 2
    center = circular_mean(q[tm, 2], z)
    values["tm_backbone_center_z_from_midplane_nm"] = float((center - midplane + z/2) % z - z/2)
    return values


def assess(work, construct, heating=None):
    point = inputs(work, construct)
    top = app.AmberPrmtopFile(str(work / "system.prmtop"))
    tm, pin, phosphorus, pairs = mapping(point, top.topology)
    initial = app.AmberInpcrdFile(str(work / "system.inpcrd"))
    box0 = np.array(initial.getBoxVectors().value_in_unit(unit.nanometer))
    require(np.array_equal(box0, np.diag(np.diagonal(box0))), "orthorhombic cell required")
    box0 = np.diagonal(box0)
    q0 = np.asarray(initial.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    leaflets = split_leaflets(q0[phosphorus, 2], box0[2])
    frames = []

    def record(step, q, box):
        require(q.shape == (point["atoms"], 3), "frame atom count differs")
        values = observables(q, box, tm, phosphorus, pairs, leaflets)
        frames.append({"step": step, **values})

    record(0, q0, box0)
    if heating is not None:
        for step in (1000, 2000):
            frame = json.loads((heating / f"state-{step}.json").read_bytes())
            require(frame["step"] == step and frame["kind"] == "geometry-frame-not-restart", "frame identity differs")
            record(step, np.asarray(frame["positions_nm"]), np.asarray(frame["box_nm"]))
    return {"construct": construct, "coordinate_sha256": point["coordinate_sha256"],
            "topology_sha256": point["topology_sha256"], "selection_sha256": pin,
            "phosphorus_atoms_per_leaflet": [len(i) for i in leaflets],
            "tm_backbone_atoms": len(tm), "qualified_for_study_temperature": False,
            "frames": frames}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("construct", choices=CONSTRAINTS)
    parser.add_argument("--heating", type=Path)
    args = parser.parse_args()
    print(json.dumps(assess(args.work, args.construct, args.heating), indent=2, allow_nan=False))
