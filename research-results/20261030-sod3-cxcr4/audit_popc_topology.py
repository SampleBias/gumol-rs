#!/usr/bin/env python3
"""Compare OpenMM representations of original and converted POPC topologies.

The comparison checks atom order, masses, nonbonded parameters, exceptions,
and constraint pairs. It does not validate a force field or a trajectory.
"""

import argparse
from collections import Counter
import json
import math

import numpy as np
import openmm as mm
from openmm import app, unit


def constraints(system):
    result = {}
    for index in range(system.getNumConstraints()):
        i, j, distance = system.getConstraintParameters(index)
        key = tuple(sorted((int(i), int(j))))
        if key in result:
            raise ValueError(f"duplicate constraint {key}")
        result[key] = distance.value_in_unit(unit.nanometer)
    return result


def nonbonded(system):
    forces = [force for force in system.getForces() if isinstance(force, mm.NonbondedForce)]
    if len(forces) != 1:
        raise ValueError(f"expected one NonbondedForce, got {len(forces)}")
    force = forces[0]
    particles = np.array([
        (charge.value_in_unit(unit.elementary_charge), sigma.value_in_unit(unit.nanometer),
         epsilon.value_in_unit(unit.kilojoule_per_mole))
        for charge, sigma, epsilon in (force.getParticleParameters(i) for i in range(force.getNumParticles()))
    ])
    exceptions = {}
    for index in range(force.getNumExceptions()):
        i, j, charge, sigma, epsilon = force.getExceptionParameters(index)
        key = tuple(sorted((int(i), int(j))))
        if key in exceptions:
            raise ValueError(f"duplicate nonbonded exception {key}")
        exceptions[key] = (charge.value_in_unit(unit.elementary_charge**2),
                           sigma.value_in_unit(unit.nanometer),
                           epsilon.value_in_unit(unit.kilojoule_per_mole))
    return particles, exceptions


def water_targets(system, topology, original_constraints):
    bonds = {}
    angles = {}
    for force in system.getForces():
        if isinstance(force, mm.HarmonicBondForce):
            for index in range(force.getNumBonds()):
                i, j, length, _ = force.getBondParameters(index)
                bonds[tuple(sorted((int(i), int(j))))] = length.value_in_unit(unit.nanometer)
        if isinstance(force, mm.HarmonicAngleForce):
            for index in range(force.getNumAngles()):
                i, j, k, theta, _ = force.getAngleParameters(index)
                angles[(min(int(i), int(k)), int(j), max(int(i), int(k)))] = theta.value_in_unit(unit.radian)
    count, max_oh, max_hh = 0, 0.0, 0.0
    for residue in topology.residues():
        if residue.name != "HOH":
            continue
        atoms = list(residue.atoms())
        oxygen = [atom.index for atom in atoms if atom.element == app.element.oxygen]
        hydrogen = sorted(atom.index for atom in atoms if atom.element == app.element.hydrogen)
        if len(atoms) != 3 or len(oxygen) != 1 or len(hydrogen) != 2:
            raise ValueError(f"unexpected water topology: {residue}")
        oxygen = oxygen[0]
        oh = [bonds[tuple(sorted((oxygen, h)))] for h in hydrogen]
        angle = angles[(hydrogen[0], oxygen, hydrogen[1])]
        hh = math.sqrt(oh[0]**2 + oh[1]**2 - 2 * oh[0] * oh[1] * math.cos(angle))
        max_oh = max(max_oh, *(abs(oh[n] - original_constraints[tuple(sorted((oxygen, h)))])
                                   for n, h in enumerate(hydrogen)))
        max_hh = max(max_hh, abs(hh - original_constraints[tuple(hydrogen)]))
        count += 1
    return {"waters": count, "max_oh_target_difference_nm": max_oh,
            "max_hh_target_difference_nm": max_hh,
            "method": "Amber equilibrium bonds and angle versus GROMACS constraints"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gromacs_top")
    parser.add_argument("gromacs_gro")
    parser.add_argument("amber_top")
    parser.add_argument("amber_crd")
    args = parser.parse_args()
    gro = app.GromacsGroFile(args.gromacs_gro)
    gromacs = app.GromacsTopFile(args.gromacs_top, periodicBoxVectors=gro.getPeriodicBoxVectors())
    amber = app.AmberPrmtopFile(args.amber_top)
    restart = app.AmberInpcrdFile(args.amber_crd)
    options = dict(nonbondedMethod=app.PME, nonbondedCutoff=1 * unit.nanometer,
                   constraints=app.HBonds, rigidWater=True)
    systems = [gromacs.createSystem(**options), amber.createSystem(**options)]
    if systems[0].getNumParticles() != systems[1].getNumParticles():
        raise ValueError("particle counts differ")
    n = systems[0].getNumParticles()
    coords = [np.asarray(p.value_in_unit(unit.nanometer)) for p in (gro.positions, restart.positions)]
    masses = [np.array([s.getParticleMass(i).value_in_unit(unit.dalton) for i in range(n)]) for s in systems]
    particles_a, exceptions_a = nonbonded(systems[0])
    particles_b, exceptions_b = nonbonded(systems[1])
    common = sorted(exceptions_a.keys() & exceptions_b.keys())
    da = np.array([exceptions_a[k] for k in common])
    db = np.array([exceptions_b[k] for k in common])
    # Sigma is irrelevant if both exception well depths are zero.
    active_lj = (da[:, 2] != 0) | (db[:, 2] != 0)
    substantial_lj = (np.abs(da[:, 2]) > 1e-6) | (np.abs(db[:, 2]) > 1e-6)
    active_particles = (np.abs(particles_a[:, 2]) > 1e-6) | (np.abs(particles_b[:, 2]) > 1e-6)
    changed_exception_sigma = np.abs(da[:, 1] - db[:, 1]) > 1e-6
    ca, cb = map(constraints, systems)
    common_constraints = ca.keys() & cb.keys()
    gromacs_atoms = list(gromacs.topology.atoms())
    amber_atoms = list(amber.topology.atoms())
    only_gromacs = sorted(ca.keys() - cb.keys())
    missing_types = Counter()
    samples = []
    for i, j in only_gromacs:
        pair = [gromacs_atoms[i], gromacs_atoms[j]]
        elements = tuple(sorted(atom.element.symbol if atom.element else "unknown" for atom in pair))
        same_residue = pair[0].residue == pair[1].residue
        missing_types[(elements, same_residue)] += 1
        if len(samples) < 3:
            samples.append({"indices": [i, j], "gromacs_residues": [atom.residue.name for atom in pair],
                            "gromacs_atoms": [atom.name for atom in pair],
                            "amber_residues": [amber_atoms[k].residue.name for k in (i, j)],
                            "amber_atoms": [amber_atoms[k].name for k in (i, j)],
                            "target_nm": ca[(i, j)]})
    result = {
        "scope": "OpenMM topology representation only; no dynamics or Gumol force check",
        "atoms": n,
        "max_coordinate_difference_nm": float(np.max(np.abs(coords[0] - coords[1]))),
        "max_mass_difference_dalton": float(np.max(np.abs(masses[0] - masses[1]))),
        "particle_max_abs_difference": dict(zip(["charge_e", "sigma_nm", "epsilon_kj_mol"],
                                                 np.max(np.abs(particles_a - particles_b), axis=0).tolist())),
        "particle_max_sigma_difference_when_epsilon_exceeds_1e-6_kj_mol": float(np.max(np.abs(particles_a[active_particles, 1] - particles_b[active_particles, 1]))),
        "exception_counts": {"gromacs": len(exceptions_a), "amber": len(exceptions_b),
                             "only_gromacs": len(exceptions_a.keys() - exceptions_b.keys()),
                             "only_amber": len(exceptions_b.keys() - exceptions_a.keys()),
                             "gromacs_charge_product_over_1e-10_e2": int(np.sum(np.abs(da[:, 0]) > 1e-10)),
                             "gromacs_epsilon_over_1e-6_kj_mol": int(np.sum(np.abs(da[:, 2]) > 1e-6))},
        "exception_max_abs_difference": {
            "charge_product_e2": float(np.max(np.abs(da[:, 0] - db[:, 0]))),
            "epsilon_kj_mol": float(np.max(np.abs(da[:, 2] - db[:, 2]))),
            "sigma_nm_for_nonzero_lj": float(np.max(np.abs(da[active_lj, 1] - db[active_lj, 1]))) if np.any(active_lj) else 0.0,
            "sigma_nm_when_epsilon_exceeds_1e-6_kj_mol": float(np.max(np.abs(da[substantial_lj, 1] - db[substantial_lj, 1]))) if np.any(substantial_lj) else 0.0,
            "sigma_difference_over_1e-6_nm_count": int(np.sum(changed_exception_sigma)),
            "max_epsilon_for_changed_sigma_kj_mol": float(np.max(np.abs(np.concatenate((da[changed_exception_sigma, 2], db[changed_exception_sigma, 2]))))) if np.any(changed_exception_sigma) else 0.0,
        },
        "constraints": {"gromacs": len(ca), "amber": len(cb),
                        "only_gromacs": len(ca.keys() - cb.keys()),
                        "only_amber": len(cb.keys() - ca.keys()),
                        "max_common_distance_difference_nm": max((abs(ca[k] - cb[k]) for k in common_constraints), default=0.0)},
        "constraint_settings": "OpenMM HBonds and rigidWater=True",
        "water_geometry": water_targets(
            amber.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * unit.nanometer,
                               constraints=None, rigidWater=False), amber.topology, ca),
        "constraints_only_in_gromacs_classified": [
            {"elements": list(elements), "same_residue": same, "count": count}
            for (elements, same), count in sorted(missing_types.items())
        ],
        "constraints_only_in_gromacs_samples": samples,
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
