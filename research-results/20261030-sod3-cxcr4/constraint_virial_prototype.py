#!/usr/bin/env python3
"""Dense instantaneous constraint-virial reference for small diagnostic systems.

Not connected to Gumol's integrators or barostats. The calculation solves the
continuous acceleration constraints; agreement with a discrete integrator at
finite timestep must be demonstrated separately. Input units: nm, ps, atomic
mass units, kJ/mol/nm, and zero-based atom indices. Orthorhombic boxes only.
"""

import argparse
import json
from pathlib import Path

import numpy as np


KJ_MOL_NM3_TO_BAR = 16.60539067173847


def evaluate(data):
    positions = np.asarray(data["positions_nm"], dtype=float)
    velocities = np.asarray(data["velocities_nm_ps"], dtype=float)
    masses = np.asarray(data["masses_u"], dtype=float)
    forces = np.asarray(data["nonconstraint_forces_kj_mol_nm"], dtype=float)
    box = np.asarray(data["box_nm"], dtype=float)
    pairs = data["constraints"]
    n = len(masses)
    if (positions.shape != (n, 3) or velocities.shape != (n, 3) or forces.shape != (n, 3)
            or box.shape != (3,) or np.any(masses <= 0) or np.any(box <= 0)
            or any(not np.isfinite(a).all() for a in (positions, velocities, masses, forces, box))):
        raise ValueError("invalid coordinates, velocities, masses, forces or box")
    if not 0 < len(pairs) <= 128:
        raise ValueError("prototype supports 1–128 constraints")
    if any(len(p) != 2 or any(not isinstance(i, int) or i < 0 or i >= n for i in p)
           or p[0] == p[1] for p in pairs):
        raise ValueError("invalid constraint indices")
    if len({tuple(sorted(p)) for p in pairs}) != len(pairs):
        raise ValueError("duplicate constraint")
    jacobian = np.zeros((len(pairs), n, 3))
    rhs = np.empty(len(pairs))
    relative_positions = []
    radial = []
    for c, (i, j) in enumerate(pairs):
        r = positions[i] - positions[j]
        r -= box * np.rint(r / box)
        if np.linalg.norm(r) < 1e-12:
            raise ValueError("overlapping constrained atoms")
        v = velocities[i] - velocities[j]
        jacobian[c, i] = r
        jacobian[c, j] = -r
        rhs[c] = -(np.dot(r, forces[i] / masses[i] - forces[j] / masses[j]) + np.dot(v, v))
        relative_positions.append(r)
        radial.append(float(np.dot(r, v)))
    if max(abs(v) for v in radial) > 1e-8:
        raise ValueError("velocities do not satisfy distance constraints")
    matrix = np.einsum("cai,dai,a->cd", jacobian, jacobian, 1.0 / masses)
    condition = float(np.linalg.cond(matrix))
    if not np.isfinite(condition) or condition > 1e12:
        raise ValueError("constraint system is singular or ill-conditioned")
    multipliers = np.linalg.solve(matrix, rhs)
    r = np.asarray(relative_positions)
    virial = np.einsum("c,ci,cj->ij", multipliers, r, r)
    kinetic = np.einsum("a,ai,aj->ij", masses, velocities, velocities)
    pressure = (kinetic + virial) / float(np.prod(box)) * KJ_MOL_NM3_TO_BAR
    return {"scope": "Instantaneous continuous-constraint diagnostic; not production pressure",
            "constraints": len(pairs), "matrix_condition_number": condition,
            "max_linear_residual": float(np.max(np.abs(matrix @ multipliers - rhs))),
            "max_radial_velocity_nm2_ps": max(abs(v) for v in radial),
            "constraint_virial_kj_mol": virial.tolist(),
            "kinetic_plus_constraint_pressure_tensor_bar": pressure.tolist(),
            "note": "Add nonconstraint virial separately when physical forces are present."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    print(json.dumps(evaluate(json.loads(args.input.read_text())), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
