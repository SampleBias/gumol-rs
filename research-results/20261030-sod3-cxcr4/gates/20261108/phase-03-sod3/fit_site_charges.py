#!/usr/bin/env python3
"""Fit and audit reduced-site point charges against the two molecular ESP grids."""

import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from audit_sequence_panel import sha
from build_solvated_panel import HISTIDINES
from metal_cluster import BOHR_A, DATA, read_geometry

BACKBONE = {"N", "H", "CA", "HA", "C", "O"}
CAP = ("CH3", "H1", "H2", "H3")


def reference_and_constraints(labels, xml):
    tree = ET.parse(xml)
    initial = np.zeros(len(labels))
    constraints = [np.ones(len(labels))]
    targets = [2.]
    for position, residue in {**HISTIDINES, 127: "ASP"}.items():
        atoms = tree.findall(f".//Residue[@name='{residue}']/Atom")
        charges = {a.get("name"): float(a.get("charge")) for a in atoms}
        if not BACKBONE <= charges.keys():
            raise ValueError(f"incomplete ff14SB template for {residue}")
        indices = {k.split(".")[1]: j for j,k in enumerate(labels) if k.startswith(f"{position}.")}
        if set(indices) - set(CAP) != charges.keys() - BACKBONE:
            raise ValueError(f"cluster and template side chains differ at residue {position}")
        backbone = sum(charges[a] for a in sorted(BACKBONE))
        for atom, index in indices.items():
            initial[index] = (backbone / 4 if atom in CAP else charges[atom])
        c = np.zeros(len(labels))
        c[[indices[a] for a in CAP]] = 1
        constraints.append(c)
        targets.append(backbone)
        equivalents = [("H1","H2"), ("H1","H3")]
        if residue == "ASP":
            equivalents.append(("OD1","OD2"))
        for first, second in equivalents:
            c = np.zeros(len(labels))
            c[indices[first]], c[indices[second]] = 1., -1.
            constraints.append(c)
            targets.append(0.)
    initial[labels.index("225.CU")] = 1.
    initial[labels.index("226.ZN")] = 2.
    matrix, target = np.array(constraints), np.array(targets)
    if np.max(np.abs(matrix @ initial-target))>1.e-8:
        raise ValueError("reference charges violate transfer constraints")
    return initial, matrix, target


def design(points, centers):
    distances = np.linalg.norm(points[:,None,:]-centers[None,:,:],axis=2)
    if not np.isfinite(distances).all() or distances.min()<=0:
        raise ValueError("invalid ESP grid geometry")
    return BOHR_A/distances


def fit(matrix, values, initial, constraints, targets, weight):
    gram = matrix.T @ matrix
    rhs = matrix.T @ values
    k = len(targets)
    charges = initial.copy()
    for step in range(1,501):
        weights = weight / np.hypot(charges-initial,.1)
        system = np.block([[gram+np.diag(weights), constraints.T],
                           [constraints, np.zeros((k,k))]])
        update = np.linalg.solve(system, np.r_[rhs+weights*initial, targets])[:len(initial)]
        if np.max(np.abs(charges-update))<1.e-9:
            return update, step
        charges = update
    raise ValueError("restrained fit did not converge")


def relative_rms(predicted, actual):
    return float(np.linalg.norm(predicted-actual)/np.linalg.norm(actual))


def evaluate(archive, xml):
    model, coords, digest = read_geometry(DATA/"results/reduced-dry-crystal.json")
    initial, c, target = reference_and_constraints(model.labels,xml)
    with np.load(archive, allow_pickle=False) as data:
        if str(data["geometry_sha256"]) != digest:
            raise ValueError("ESP belongs to a different geometry")
        x, y = design(data["train_A"],coords), data["train_Eh_per_e"]
        test, actual = design(data["holdout_A"],coords), data["holdout_Eh_per_e"]
        energy = float(data["energy_Eh"])
    cases = {}
    for weight in (.0005,.00025,.001):
        q, steps = fit(x,y,initial,c,target,weight)
        error = float(np.max(np.abs(c @ q-target)))
        if not np.isfinite(q).all() or error>=1.e-8:
            raise ValueError("invalid constrained charge fit")
        cases[str(weight)] = {"iterations":steps,"constraint_max_e":error,
                              "training_rrms":relative_rms(x @ q,y),
                              "rotated_grid_rrms":relative_rms(test @ q,actual),
                              "charges_e":dict(zip(model.labels,q,strict=True))}
    return {"geometry_sha256":digest, "esp_sha256":sha(archive.read_bytes()),
            "ff14SB_xml_sha256":sha(xml.read_bytes()),"energy_Eh":energy,
            "surface_points":[len(y),len(actual)],"net_charge_e":2.,
            "baseline_rrms":[relative_rms(x @ initial,y),relative_rms(test @ initial,actual)],
            "weight":.0005,"cases":cases,
            "interpolation_screen_pass":cases["0.0005"]["rotated_grid_rrms"]<.10}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("ff14SB_xml",type=Path)
    args=p.parse_args()
    print(json.dumps(evaluate(args.archive,args.ff14SB_xml),indent=2,allow_nan=False))
