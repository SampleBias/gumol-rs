#!/usr/bin/env python3
"""Measure water constraint distances in a short diagnostic XYZ trajectory."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("amber_top", type=Path)
    parser.add_argument("amber_crd", type=Path)
    parser.add_argument("xyz", type=Path)
    args = parser.parse_args()
    top = app.AmberPrmtopFile(str(args.amber_top))
    restart = app.AmberInpcrdFile(str(args.amber_crd))
    box_matrix = np.asarray(restart.boxVectors.value_in_unit(unit.angstrom))
    if not np.allclose(box_matrix, np.diag(np.diag(box_matrix)), atol=1e-12):
        raise ValueError("only an orthorhombic fixed box is supported")
    box = np.diag(box_matrix)
    system = top.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * unit.nanometer,
                              constraints=None, rigidWater=False)
    bonds, angles = {}, {}
    for force in system.getForces():
        if isinstance(force, mm.HarmonicBondForce):
            for i in range(force.getNumBonds()):
                a, b, r, _ = force.getBondParameters(i)
                bonds[tuple(sorted((int(a), int(b))))] = r.value_in_unit(unit.angstrom)
        elif isinstance(force, mm.HarmonicAngleForce):
            for i in range(force.getNumAngles()):
                a, b, c, theta, _ = force.getAngleParameters(i)
                angles[(min(int(a), int(c)), int(b), max(int(a), int(c)))] = theta.value_in_unit(unit.radian)
    indices, targets = [], []
    for residue in top.topology.residues():
        if residue.name != "HOH":
            continue
        atoms = list(residue.atoms())
        oxygen = [a.index for a in atoms if a.element == app.element.oxygen]
        hydrogen = sorted(a.index for a in atoms if a.element == app.element.hydrogen)
        if len(atoms) != 3 or len(oxygen) != 1 or len(hydrogen) != 2:
            raise ValueError(f"unexpected water residue {residue}")
        o, (h1, h2) = oxygen[0], hydrogen
        a, b = bonds[tuple(sorted((o, h1)))], bonds[tuple(sorted((o, h2)))]
        theta = angles[(h1, o, h2)]
        hh = math.sqrt(a*a + b*b - 2*a*b*math.cos(theta))
        indices.append((o, h1, h2))
        targets.append((a, b, hh))
    indices, targets = np.asarray(indices), np.asarray(targets)
    if indices.shape != (5120, 3):
        raise ValueError(f"expected 5120 waters, got {len(indices)}")
    frame_stats = []
    with args.xyz.open(encoding="utf8") as stream:
        while line := stream.readline():
            if not line.strip():
                continue
            n = int(line)
            if n != system.getNumParticles():
                raise ValueError(f"unexpected frame atom count {n}")
            if not stream.readline():
                raise ValueError("missing XYZ comment")
            xyz = np.empty((n, 3))
            for index in range(n):
                fields = stream.readline().split()
                if len(fields) < 4:
                    raise ValueError("incomplete XYZ frame")
                xyz[index] = [float(value) for value in fields[1:4]]
            positions = xyz[indices]
            pairs = [(0, 1), (0, 2), (1, 2)]
            distances = []
            for left, right in pairs:
                delta = positions[:, left] - positions[:, right]
                delta -= box * np.rint(delta / box)
                distances.append(np.linalg.norm(delta, axis=1))
            error = np.abs(np.stack(distances, axis=1) - targets)
            frame_stats.append({"frame": len(frame_stats),
                                "max_oh_error_angstrom": float(np.max(error[:, :2])),
                                "max_hh_error_angstrom": float(np.max(error[:, 2])),
                                "rms_all_distance_error_angstrom": float(np.sqrt(np.mean(error**2)))})
    if not frame_stats:
        raise ValueError("trajectory has no frames")
    print(json.dumps({"scope": "Short diagnostic trajectory; XYZ output precision limits measured errors",
                      "topology_sha256": hashlib.sha256(args.amber_top.read_bytes()).hexdigest(),
                      "trajectory_sha256": hashlib.sha256(args.xyz.read_bytes()).hexdigest(),
                      "water_molecules": len(indices), "frames": frame_stats}, indent=2))


if __name__ == "__main__":
    main()
