#!/usr/bin/env python3
"""Component-wise continuous constraint diagnostic, never production pressure.

Solves independent connected sets of distance constraints using the small dense
reference. This avoids constructing a matrix across unrelated water molecules;
it does not resolve discrete integrator timing or virial contributions from
nonconstraint forces. Each connected component is limited to 128 constraints.
Input units and limitations otherwise match constraint_virial_prototype.py.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from constraint_virial_prototype import KJ_MOL_NM3_TO_BAR, evaluate as evaluate_component


def evaluate(data):
    positions = np.asarray(data["positions_nm"], dtype=float)
    velocities = np.asarray(data["velocities_nm_ps"], dtype=float)
    masses = np.asarray(data["masses_u"], dtype=float)
    forces = np.asarray(data["nonconstraint_forces_kj_mol_nm"], dtype=float)
    box = np.asarray(data["box_nm"], dtype=float)
    pairs = data["constraints"]
    n = len(masses)
    if (positions.shape != (n, 3) or velocities.shape != (n, 3)
            or forces.shape != (n, 3) or box.shape != (3,)
            or np.any(masses <= 0) or np.any(box <= 0)
            or any(not np.isfinite(a).all() for a in (positions, velocities, masses, forces, box))):
        raise ValueError("invalid coordinates, velocities, masses, forces or box")
    if not pairs:
        raise ValueError("at least one constraint is required")
    if any(len(p) != 2 or any(type(i) is not int or i < 0 or i >= n for i in p)
           or p[0] == p[1] for p in pairs):
        raise ValueError("invalid constraint indices")
    if len({tuple(sorted(p)) for p in pairs}) != len(pairs):
        raise ValueError("duplicate constraint")

    parent = list(range(n))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in pairs:
        parent[root(i)] = root(j)
    groups = {}
    for i, j in pairs:
        groups.setdefault(root(i), []).append((i, j))

    virial = np.zeros((3, 3))
    max_condition = max_residual = max_radial = 0.0
    for group in groups.values():
        if len(group) > 128:
            raise ValueError("component exceeds 128 constraints")
        atoms = sorted({atom for pair in group for atom in pair})
        local = {atom: index for index, atom in enumerate(atoms)}
        result = evaluate_component({
            "positions_nm": positions[atoms], "velocities_nm_ps": velocities[atoms],
            "masses_u": masses[atoms], "nonconstraint_forces_kj_mol_nm": forces[atoms],
            "box_nm": box, "constraints": [[local[i], local[j]] for i, j in group],
        })
        virial += np.asarray(result["constraint_virial_kj_mol"])
        max_condition = max(max_condition, result["matrix_condition_number"])
        max_residual = max(max_residual, result["max_linear_residual"])
        max_radial = max(max_radial, result["max_radial_velocity_nm2_ps"])
    # Include all atoms here, even those with no constraints.
    kinetic = np.einsum("a,ai,aj->ij", masses, velocities, velocities)
    pressure = (kinetic + virial) / float(np.prod(box)) * KJ_MOL_NM3_TO_BAR
    return {
        "scope": "Instantaneous continuous-constraint diagnostic; not production pressure",
        "constraints": len(pairs), "components": len(groups),
        "largest_component_constraints": max(len(group) for group in groups.values()),
        "max_component_condition_number": max_condition,
        "max_linear_residual": max_residual, "max_radial_velocity_nm2_ps": max_radial,
        "constraint_virial_kj_mol": virial.tolist(),
        "kinetic_plus_constraint_pressure_tensor_bar": pressure.tolist(),
        "note": "Add nonconstraint virial separately when physical forces are present.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    print(json.dumps(evaluate(json.loads(args.input.read_text())), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
