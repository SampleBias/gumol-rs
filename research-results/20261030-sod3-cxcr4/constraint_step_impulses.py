#!/usr/bin/env python3
"""One-step SHAKE/RATTLE impulse diagnostic; not connected to Gumol pressure.

An independent dense, small-system experiment. Both nonconstraint forces are
explicit inputs, in kJ/mol/nm; the final force must be evaluated at the final
positions by the caller. Orthorhombic boxes only. The reported impulse-weighted
virial is a candidate *step average*, not a claim about GROMACS or Gumol's
instantaneous barostat convention. Cell scaling and thermostats are excluded.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from constraint_virial_prototype import evaluate as validate_initial_state


def step(data, dt, final_forces):
    validate_initial_state(data)
    if not np.isfinite(dt) or dt <= 0:
        raise ValueError("timestep must be positive and finite")
    x0 = np.asarray(data["positions_nm"], dtype=float)
    v0 = np.asarray(data["velocities_nm_ps"], dtype=float)
    mass = np.asarray(data["masses_u"], dtype=float)
    f0 = np.asarray(data["nonconstraint_forces_kj_mol_nm"], dtype=float)
    f1 = np.asarray(final_forces, dtype=float)
    box = np.asarray(data["box_nm"], dtype=float)
    pairs = data["constraints"]
    if f1.shape != f0.shape or not np.isfinite(f1).all():
        raise ValueError("invalid final forces")

    def jacobian(positions):
        r = np.array([positions[i] - positions[j] for i, j in pairs])
        r -= box * np.rint(r / box)
        jmat = np.zeros((len(pairs), len(mass), 3))
        for c, (i, j) in enumerate(pairs):
            jmat[c, i] = r[c]
            jmat[c, j] = -r[c]
        return r, jmat

    r0, j0 = jacobian(x0)
    target_sq = np.einsum("ci,ci->c", r0, r0)
    half = v0 + 0.5 * dt * f0 / mass[:, None]
    xfree = x0 + dt * half
    x1 = xfree.copy()
    lam_pos = np.zeros(len(pairs))
    for iteration in range(100):
        r1, j1 = jacobian(x1)
        residual = 0.5 * (np.einsum("ci,ci->c", r1, r1) - target_sq)
        if np.max(np.abs(residual)) < 1e-14:
            break
        matrix = np.einsum("cai,dai,a->cd", j1, j0, 1 / mass)
        increment = np.linalg.solve(matrix, -residual)
        lam_pos += increment
        x1 += np.einsum("c,cai,a->ai", increment, j0, 1 / mass)
    else:
        raise ValueError("position projection did not converge")
    half += (x1 - xfree) / dt
    before_projection = half + 0.5 * dt * f1 / mass[:, None]
    r1, j1 = jacobian(x1)
    matrix = np.einsum("cai,dai,a->cd", j1, j1, 1 / mass)
    lam_vel = np.linalg.solve(matrix, -np.einsum("cai,ai->c", j1, before_projection))
    v1 = before_projection + np.einsum("c,cai,a->ai", lam_vel, j1, 1 / mass)
    position_virial = np.einsum("c,ci,cj->ij", lam_pos / dt**2, r0, r0)
    velocity_virial = np.einsum("c,ci,cj->ij", lam_vel / dt, r1, r1)
    return {"scope": "Candidate step-averaged SHAKE/RATTLE impulse virial; diagnostic only",
            "positions_nm": x1.tolist(), "velocities_nm_ps": v1.tolist(),
            "position_projection_virial_kj_mol": position_virial.tolist(),
            "velocity_projection_virial_kj_mol": velocity_virial.tolist(),
            "candidate_step_average_virial_kj_mol": (position_virial + velocity_virial).tolist(),
            "position_iterations": iteration,
            "max_squared_distance_residual_nm2": float(np.max(np.abs(2 * residual))),
            "max_radial_velocity_nm2_ps": float(np.max(np.abs(np.einsum("cai,ai->c", j1, v1))))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--dt-ps", type=float, required=True)
    parser.add_argument("--final-forces", type=Path, required=True,
                        help="JSON array of nonconstraint forces at the final positions")
    args = parser.parse_args()
    print(json.dumps(step(json.loads(args.input.read_text()), args.dt_ps,
                          json.loads(args.final_forces.read_text())), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
