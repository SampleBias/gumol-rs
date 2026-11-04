#!/usr/bin/env python3
"""Audit explicit [ pairs_nb ] terms in the recorded POPC topology.

The analytical energy/force sum is a diagnostic using minimum-image distances
in the orthorhombic Amber restart. It is not a substitute for a GROMACS rerun.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

from audit_popc_topology import nonbonded

EXPECTED = "fe563e68ad5a6759b1279c483ec4be77580bfdca570bac07d2322fa6d2a56959"
COULOMB_KJ_NM_MOL_E2 = 138.935456


def parse_pairs(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != EXPECTED:
        raise ValueError("unexpected source topology checksum")
    section = None
    rows = []
    for line in data.decode("ascii").splitlines():
        content = line.split(";", 1)[0].strip()
        if not content:
            continue
        if content.startswith("[") and content.endswith("]"):
            section = content[1:-1].strip().lower()
            continue
        if section == "pairs_nb":
            parts = content.split()
            if len(parts) != 7 or parts[2] != "1":
                raise ValueError(f"unsupported pairs_nb entry: {content}")
            i, j = int(parts[0]) - 1, int(parts[1]) - 1
            rows.append((i, j, *map(float, parts[3:])))
    if not rows:
        raise ValueError("no pairs_nb entries")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gromacs_top", type=Path)
    parser.add_argument("amber_top", type=Path)
    parser.add_argument("amber_crd", type=Path)
    parser.add_argument("--verify-openmm", action="store_true",
                        help="compare the pair sum with an independent OpenMM CustomBondForce")
    args = parser.parse_args()
    rows = parse_pairs(args.gromacs_top)
    indexes = np.asarray([(r[0], r[1]) for r in rows], dtype=int)
    keys = [tuple(sorted(pair)) for pair in indexes.tolist()]
    if len(set(keys)) != len(keys):
        raise ValueError("duplicate pairs_nb entries require separate interpretation")
    params = np.asarray([r[2:] for r in rows], dtype=float)
    qi, qj, sigma, epsilon = params.T
    if np.any(sigma < 0) or np.any(epsilon < 0):
        raise ValueError("negative Lennard-Jones parameters")
    topology = app.AmberPrmtopFile(str(args.amber_top))
    restart = app.AmberInpcrdFile(str(args.amber_crd))
    vectors = restart.boxVectors.value_in_unit(unit.nanometer)
    matrix = np.asarray(vectors)
    if not np.allclose(matrix, np.diag(np.diag(matrix)), atol=1e-12):
        raise ValueError("only an orthorhombic box is supported")
    xyz = restart.positions.value_in_unit(unit.nanometer)
    xyz = np.asarray(xyz)
    if np.min(indexes) < 0 or np.max(indexes) >= len(xyz):
        raise ValueError("pair index outside coordinate array")
    delta = xyz[indexes[:, 0]] - xyz[indexes[:, 1]]
    box = np.diag(matrix)
    delta -= box * np.rint(delta / box)
    radius = np.linalg.norm(delta, axis=1)
    if np.any(radius <= 0):
        raise ValueError("overlapping atoms in a pairs_nb entry")
    ratio6 = (sigma / radius)**6
    coulomb = COULOMB_KJ_NM_MOL_E2 * qi * qj / radius
    lj = 4 * epsilon * (ratio6**2 - ratio6)
    scale = COULOMB_KJ_NM_MOL_E2 * qi * qj / radius**3
    scale += 24 * epsilon * (2 * ratio6**2 - ratio6) / radius**2
    pair_forces = scale[:, None] * delta
    forces = np.zeros_like(xyz)
    np.add.at(forces, indexes[:, 0], pair_forces)
    np.add.at(forces, indexes[:, 1], -pair_forces)
    system = topology.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * unit.nanometer,
                                   constraints=None, rigidWater=False)
    _, exceptions = nonbonded(system)
    exception_count = sum(key in exceptions for key in keys)
    result = {
        "scope": "Analytical explicit pairs_nb terms; not an independent GROMACS evaluation",
        "source_sha256": EXPECTED,
        "coordinate_sha256": hashlib.sha256(args.amber_crd.read_bytes()).hexdigest(),
        "entries": len(rows), "unique_pairs": len(keys),
        "included_in_openmm_exception_pairs": exception_count,
        "not_in_openmm_exception_pairs": len(keys) - exception_count,
        "nonzero_charge_products": int(np.count_nonzero(qi * qj)),
        "nonzero_epsilon": int(np.count_nonzero(epsilon)),
        "coulomb_energy_kj_mol": float(np.sum(coulomb)),
        "lennard_jones_energy_kj_mol": float(np.sum(lj)),
        "sum_energy_kj_mol": float(np.sum(coulomb + lj)),
        "added_force_component_rms_kj_mol_nm": float(np.sqrt(np.mean(forces * forces))),
        "added_force_max_atom_kj_mol_nm": float(np.max(np.linalg.norm(forces, axis=1))),
        "minimum_pair_distance_nm": float(np.min(radius)),
        "maximum_pair_distance_nm": float(np.max(radius)),
        "assumptions": "One POPC_128 molecule in this checksum-verified topology; minimum-image orthorhombic pair distances; plain Coulomb and Lennard-Jones, no cutoff.",
    }
    if args.verify_openmm:
        pair_system = mm.System()
        for _ in range(len(xyz)):
            pair_system.addParticle(1.0)
        pair_system.setDefaultPeriodicBoxVectors(*restart.boxVectors)
        force = mm.CustomBondForce("138.935456*qi*qj/r+4*eps*((sig/r)^12-(sig/r)^6)")
        for name in ("qi", "qj", "sig", "eps"):
            force.addPerBondParameter(name)
        force.setUsesPeriodicBoundaryConditions(True)
        for i, j, a, b, sig, eps in rows:
            force.addBond(i, j, [a, b, sig, eps])
        pair_system.addForce(force)
        integrator = mm.VerletIntegrator(0.001 * unit.picoseconds)
        context = mm.Context(pair_system, integrator, mm.Platform.getPlatformByName("CPU"), {"Threads": "4"})
        context.setPositions(restart.positions)
        state = context.getState(getEnergy=True, getForces=True)
        reference_energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        reference_forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
        difference = forces - reference_forces
        result["openmm_custom_bond_verification"] = {
            "energy_difference_kj_mol": float(np.sum(coulomb + lj) - reference_energy),
            "force_component_rms_difference_kj_mol_nm": float(np.sqrt(np.mean(difference * difference))),
            "max_atom_force_difference_kj_mol_nm": float(np.max(np.linalg.norm(difference, axis=1))),
        }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
