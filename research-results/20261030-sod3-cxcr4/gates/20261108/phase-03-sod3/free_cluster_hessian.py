#!/usr/bin/env python3
"""Recover the dry first-shell Hessian on every unconstrained Cartesian coordinate."""

import argparse
import io
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from metal_cluster import BOHR_A, read_geometry
from relax_metal_cluster import ElectronicModel


MASS_U = {"H":1.0080,"C":12.011,"N":14.007,"O":15.999,"Cu":63.546,"Zn":65.38}


def signed_wavenumbers(raw, elements):
    masses = np.repeat([MASS_U[e] for e in elements],3)
    symmetric = (raw+raw.T)/2
    if symmetric.shape != (len(masses),len(masses)):
        raise ValueError("mass list does not span the free Cartesian space")
    eig = np.linalg.eigvalsh(symmetric/np.sqrt(np.outer(masses,masses)))
    # sqrt(Eh/(bohr² u))/(2 pi c) in cm^-1 using CODATA 2022.
    return 5140.487143611565*np.sign(eig)*np.sqrt(abs(eig))


def free_block(model, coordinates, free, step):
    indices = np.flatnonzero(np.repeat(free, 3))
    raw = np.empty((len(indices), len(indices)))
    for j, index in enumerate(indices):
        plus, minus = coordinates.copy(), coordinates.copy()
        plus.flat[index] += step
        minus.flat[index] -= step
        _, grad_plus = model.evaluate(plus)
        _, grad_minus = model.evaluate(minus)
        raw[:, j] = (grad_plus.ravel()[indices] - grad_minus.ravel()[indices]) / (2*step)
    return raw


def characterize(raw):
    if raw.ndim != 2 or raw.shape[0] != raw.shape[1] or not np.isfinite(raw).all():
        raise ValueError("invalid Cartesian Hessian")
    eig = np.linalg.eigvalsh((raw + raw.T)/2)
    return {"free_dimensions": len(eig), "max_asymmetry_Eh_per_bohr2": float(np.max(np.abs(raw-raw.T))),
            "symmetric_eigenvalues_Eh_per_bohr2": eig.tolist()}


def calculate(path, matrix_path):
    cluster, coords, digest = read_geometry(path)
    step = .002
    model = ElectronicModel(cluster.elements, coords, 2, cluster.unpaired)
    raw = free_block(model, coords/BOHR_A, cluster.movable, step)
    data = io.BytesIO()
    np.savez_compressed(data, free_cartesian_hessian=raw)
    encoded = data.getvalue()
    result = {"parent_sha256": digest, "matrix_sha256": sha(encoded), "matrix_file": matrix_path.name,
              "state": cluster.state, "start": cluster.start, "water": cluster.water, "step_bohr": step,
              "free_atom_labels_in_xyz_order": [k for k,moving in zip(cluster.labels, cluster.movable) if moving],
              **characterize(raw)}
    matrix_path.write_bytes(encoded)
    return result


def check_modes(path, matrix_path):
    cluster, coords, digest = read_geometry(path)
    with np.load(matrix_path,allow_pickle=False) as archive:
        raw = archive["free_cartesian_hessian"]
    eig, directions = np.linalg.eigh((raw+raw.T)/2)
    model = ElectronicModel(cluster.elements, coords, 2, cluster.unpaired)
    results = []
    for i in range(3):
        direction = np.zeros_like(coords)
        direction[cluster.movable] = directions[:,i].reshape(-1,3)
        step = .008
        _, plus = model.evaluate(coords/BOHR_A + step*direction)
        _, minus = model.evaluate(coords/BOHR_A - step*direction)
        projected = float(np.sum(direction*(plus-minus))/(2*step))
        results.append({"eigenvalue_Eh_per_bohr2": float(eig[i]),
                        "directional_curvature_Eh_per_bohr2": projected})
    return {"parent_sha256":digest,"matrix_sha256":sha(matrix_path.read_bytes()),
            "step_bohr":step,"three_softest_modes":results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("relaxation", type=Path)
    parser.add_argument("matrix_output", type=Path)
    parser.add_argument("--check-modes",action="store_true",help="read an existing Hessian and displace the three softest modes")
    args = parser.parse_args()
    action = check_modes if args.check_modes else calculate
    print(json.dumps(action(args.relaxation,args.matrix_output),indent=2,allow_nan=False))
