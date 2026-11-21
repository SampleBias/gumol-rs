#!/usr/bin/env python3
"""Compare frozen reduced-site parameters with vacuum forces at four exported chain A geometries."""

import argparse
import csv
import json
from importlib.metadata import version
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from build_model_targets import ROLES
from fit_metal_springs import METALS, atom_parameters, nonbonded
from metal_cluster import BOHR_A, DATA, prepare
from relax_metal_cluster import ElectronicModel


def exported_site(package, model):
    manifest = json.loads((package/"build.json").read_bytes())
    for name, digest in manifest["files_sha256"].items():
        if sha((package/name).read_bytes()) != digest:
            raise ValueError(f"package checksum mismatch for {name}")
    with (package/"solute-atoms.tsv").open() as stream:
        indices = {(r["mature_or_hetero"], r["atom"]): int(r["amber_index"])-1
                   for r in csv.DictReader(stream, delimiter="\t") if r["chain"] == "A"}
    # Each Amber restart line holds six F12.7 values (two atoms).
    with (package/"system.inpcrd").open() as stream:
        next(stream)
        if int(next(stream).split()[0]) != manifest["particles"]:
            raise ValueError("Amber restart atom count differs")
        data = np.genfromtxt(stream, delimiter=12, max_rows=max(indices.values())//2+1)
    xyz = data.reshape(-1, 3)
    coords = model.coords.copy()
    for i, label in enumerate(model.labels):
        residue, atom = label.split(".")
        if atom in ("H1","H2","H3"):
            continue  # The methyl cap hydrogens belong to the cluster.
        coords[i] = xyz[indices[residue, "CA" if atom=="CH3" else atom]]
    if not np.isfinite(coords).all() or not np.allclose(coords[~model.movable],
            model.coords[~model.movable], rtol=0, atol=1.e-6):
        raise ValueError("exported site differs at the cap anchors or has nonfinite coordinates")
    return coords, manifest["files_sha256"]


def spring_forces(points, labels, springs):
    forces = np.zeros((len(METALS), 3))
    for spring in springs:
        k = spring["k_Eh_per_bohr2"]
        if k == 0:
            continue
        metal = spring["metal"]
        axis = points[labels.index(metal)] - points[labels.index(spring["donor"])]
        length = np.linalg.norm(axis)
        forces[METALS.index(metal)] += k*(spring["equilibrium_A"]/BOHR_A-length)*axis/length
    return forces


def evaluate(packages, xml, records):
    raw = (records/"reduced-charges.json").read_bytes()
    charges = json.loads(raw)
    if sha((xml/"protein.ff14SB.xml").read_bytes()) != charges["ff14SB_xml_sha256"]:
        raise ValueError("charge fit and evaluation use different protein parameters")
    model = prepare("reduced")
    q = charges["cases"][str(charges["weight"])]["charges_e"]
    params = atom_parameters(model.labels, q, xml)
    models = {}
    sources = {}
    for choice in ("both","OD1","OD2"):
        data = (records/f"reduced-springs-{choice}.json").read_bytes()
        record = json.loads(data)
        if record["charge_fit_sha256"] != sha(raw) or record["aspartate_donors"] != choice:
            raise ValueError(f"inconsistent frozen fit for {choice}")
        models[choice] = record["springs"]
        sources[choice] = sha(data)
    metal = [model.labels.index(m) for m in METALS]
    cases = {}
    for name in ROLES:
        coords, hashes = exported_site(packages/name, model)
        points = coords/BOHR_A
        electronic = ElectronicModel(model.elements, coords, 2, model.unpaired)
        _, gradient = electronic.evaluate(points)
        target = -gradient[metal]
        base = nonbonded(points, metal, params).reshape(2,3)
        fits = {}
        for choice, springs in models.items():
            prediction = base + spring_forces(points, model.labels, springs)
            errors = np.linalg.norm(prediction-target, axis=1)
            fits[choice] = {"predicted_Eh_per_bohr": prediction.tolist(),
                            "metal_vector_errors_Eh_per_bohr": errors.tolist(),
                            "screen_pass": bool(max(errors) < .005)}
        cases[name] = {"files_sha256": hashes, "coords_A": coords.tolist(),
                       "GFN2_force_Eh_per_bohr": target.tolist(), "models": fits}
    return {"chain": "A", "state": "dry reduced first shell in vacuum", "labels": model.labels,
            "metal_order": METALS, "tblite": version("tblite"), "spring_file_sha256": sources,
            "charge_fit_sha256": sha(raw), "cases": cases}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("packages", type=Path)
    p.add_argument("amber14_xml", type=Path)
    p.add_argument("--records", type=Path, default=DATA/"environment")
    args = p.parse_args()
    print(json.dumps(evaluate(args.packages, args.amber14_xml, args.records), indent=2, allow_nan=False))
