#!/usr/bin/env python3
"""Relax a capped SOD3 metal site with 14 fixed carbon anchors and evaluate its metal curvature."""

import argparse
from importlib.metadata import version
import json

import numpy as np

from metal_cluster import BOHR_A, PINS, STATES, STARTS, Z, prepare

TOL = 2.e-4  # Hartree/bohr, maximum free Cartesian component


class ElectronicModel:
    def __init__(self, elements, coords_A, charge, unpaired):
        from tblite.interface import Calculator
        self.calculator = Calculator("GFN2-xTB", [Z[s] for s in elements], coords_A / BOHR_A,
                                     charge=float(charge), uhf=unpaired)
        self.calculator.add("spin-polarization", 1.0)
        self.calculator.set("verbosity", 0)
        self.calculator.set("accuracy", 0.01)
        self.calculator.set("max-iter", 500)

    def evaluate(self, coords):
        self.calculator.update(positions=coords)
        result = self.calculator.singlepoint()
        energy, gradient = float(result.get("energy")), result.get("gradient")
        if not np.isfinite(energy) or not np.isfinite(gradient).all():
            raise ValueError("nonfinite electronic result")
        return energy, gradient


def optimize(cluster, model):
    from scipy.optimize import minimize
    p = cluster.coords.copy() / BOHR_A
    free = cluster.movable

    def objective(flat):
        p[free] = flat.reshape(-1, 3)
        energy, gradient = model.evaluate(p)
        return energy, gradient[free].ravel()

    initial_energy, _ = objective(p[free].ravel())
    result = minimize(objective, p[free].ravel(), method="L-BFGS-B", jac=True,
                      options={"gtol": TOL, "ftol": 0., "maxiter": 600, "maxls": 40, "maxcor": 15})
    energy, gradient = objective(result.x)
    max_gradient = float(np.max(np.abs(gradient)))
    if not result.success or max_gradient > TOL:
        raise ValueError(f"relaxation incomplete: {result.message}, max free gradient {max_gradient}")
    return p, {"initial_energy_Eh": initial_energy, "final_energy_Eh": energy,
               "iterations": result.nit, "max_abs_free_gradient_Eh_per_bohr": max_gradient}


def metal_block(cluster, model, p, step):
    indices = [cluster.labels.index(m) for m in ("225.CU", "226.ZN")]
    block = np.empty((6, 6))
    for j in range(6):
        delta = np.zeros_like(p)
        delta[indices[j // 3], j % 3] = step
        _, plus = model.evaluate(p + delta)
        _, minus = model.evaluate(p - delta)
        block[:, j] = ((plus[indices] - minus[indices]) / (2 * step)).ravel()
    return block


def calculate(cluster):
    model = ElectronicModel(cluster.elements, cluster.coords, 2, cluster.unpaired)
    p, relaxation = optimize(cluster, model)
    block = metal_block(cluster, model, p, 0.002)
    coarser = metal_block(cluster, model, p, 0.004)
    symmetric = (block + block.T) / 2
    return {"state": cluster.state, "water": cluster.water, "start": cluster.start, "input_sha256": PINS,
            "software": {s: version(s) for s in ("numpy", "scipy", "tblite")},
            "formal_charge": 2, "unpaired": cluster.unpaired, "elements": cluster.elements, "labels": cluster.labels,
            "frozen_labels": [s for s, free in zip(cluster.labels, cluster.movable) if not free],
            "initial_distances_A": cluster.distances(cluster.coords), **relaxation,
            "final_xyz_A": (p * BOHR_A).tolist(), "final_distances_A": cluster.distances(p * BOHR_A),
            "metal_partial_hessian_Eh_per_bohr2": block.tolist(),
            "max_asymmetry_Eh_per_bohr2": float(np.max(np.abs(block - block.T))),
            "max_step_change_Eh_per_bohr2": float(np.max(np.abs(block - coarser))),
            "symmetric_metal_block_eigenvalues_Eh_per_bohr2": np.linalg.eigvalsh(symmetric).tolist()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("state", choices=STATES)
    parser.add_argument("--water", action="store_true")
    parser.add_argument("--start", choices=STARTS, default="crystal")
    args = parser.parse_args()
    print(json.dumps(calculate(prepare(args.state, args.water, args.start)), indent=2, allow_nan=False))
