#!/usr/bin/env python3
"""Diagnostic comparison of the downloaded POPC system and its Amber conversion.

This compares one configuration, not an ensemble or a validation of Gumol.
Run with the OpenMM environment after the paths supplied below are populated.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit


def evaluate(system, positions, box):
    for index, force in enumerate(system.getForces()):
        force.setForceGroup(index)
    integrator = mm.VerletIntegrator(0.001 * unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName("CPU"), {"Threads": "4"})
    context.setPeriodicBoxVectors(*box)
    context.setPositions(positions)
    state = context.getState(getEnergy=True, getForces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoules_per_mole / unit.nanometer)
    components = {}
    for index, force in enumerate(system.getForces()):
        energy_part = context.getState(getEnergy=True, groups=1 << index).getPotentialEnergy()
        components[f"{index}:{type(force).__name__}"] = energy_part.value_in_unit(unit.kilojoules_per_mole)
    del context, integrator
    return energy, forces, components


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("gromacs_top")
    parser.add_argument("gromacs_gro")
    parser.add_argument("amber_top")
    parser.add_argument("amber_crd")
    parser.add_argument("--gumol-snapshot")
    parser.add_argument("--openmm-snapshot", help="write Amber OpenMM energy and forces for comparisons")
    parser.add_argument("--compare-at-amber-coordinates", action="store_true",
                        help="evaluate both topologies at the Amber restart coordinates and box")
    parser.add_argument("--restore-source-pairs-nb", action="store_true",
                        help="install the source topology's explicit pairs_nb parameters in OpenMM")
    parser.add_argument("--ewald-error-tolerance", type=float, help="OpenMM PME error tolerance")
    parser.add_argument("--no-dispersion-correction", action="store_true")
    args = parser.parse_args()
    gro = app.GromacsGroFile(args.gromacs_gro)
    top = app.GromacsTopFile(args.gromacs_top, periodicBoxVectors=gro.getPeriodicBoxVectors())
    amber = app.AmberPrmtopFile(args.amber_top)
    restart = app.AmberInpcrdFile(args.amber_crd)
    opts = dict(nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometers, constraints=None, rigidWater=False)
    first = top.createSystem(**opts)
    second = amber.createSystem(**opts)
    restored_pairs = 0
    if args.restore_source_pairs_nb:
        from audit_pairs_nb import parse_pairs

        first_force = next(force for force in first.getForces() if isinstance(force, mm.NonbondedForce))
        exception_indices = {}
        for index in range(first_force.getNumExceptions()):
            i, j, _, _, _ = first_force.getExceptionParameters(index)
            key = tuple(sorted((int(i), int(j))))
            if key in exception_indices:
                raise ValueError(f"duplicate exception {key}")
            exception_indices[key] = index
        for i, j, qi, qj, sigma, epsilon in parse_pairs(Path(args.gromacs_top)):
            key = tuple(sorted((i, j)))
            if key not in exception_indices:
                raise ValueError(f"source pairs_nb is not an excluded pair: {key}")
            first_force.setExceptionParameters(exception_indices[key], i, j,
                                               qi * qj * unit.elementary_charge**2,
                                               sigma * unit.nanometer,
                                               epsilon * unit.kilojoule_per_mole)
            restored_pairs += 1
        for system in (first, second):
            for force in system.getForces():
                if isinstance(force, mm.NonbondedForce):
                    force.setExceptionsUsePeriodicBoundaryConditions(True)
    for system in (first, second):
        for force in system.getForces():
            if isinstance(force, mm.NonbondedForce):
                if args.ewald_error_tolerance is not None:
                    if not 0 < args.ewald_error_tolerance < 1:
                        parser.error("--ewald-error-tolerance must be between 0 and 1")
                    force.setEwaldErrorTolerance(args.ewald_error_tolerance)
                if args.no_dispersion_correction:
                    force.setUseDispersionCorrection(False)
    first_positions = restart.positions if args.compare_at_amber_coordinates else gro.positions
    first_box = restart.boxVectors if args.compare_at_amber_coordinates else gro.getPeriodicBoxVectors()
    first_energy, first_forces, _ = evaluate(first, first_positions, first_box)
    second_energy, second_forces, components = evaluate(second, restart.positions, restart.boxVectors)
    if args.openmm_snapshot:
        with open(args.openmm_snapshot, "w", encoding="utf8") as snapshot:
            snapshot.write(f"energy_kj_mol {second_energy:.12f}\n")
            np.savetxt(snapshot, second_forces, fmt="%.12f")
    if args.no_dispersion_correction:
        no_dispersion_energy = second_energy
    else:
        for force in second.getForces():
            if isinstance(force, mm.NonbondedForce):
                force.setUseDispersionCorrection(False)
        no_dispersion_energy, _, _ = evaluate(second, restart.positions, restart.boxVectors)
    delta = second_forces - first_forces
    result = {
        "atoms": len(first_forces),
        "coordinate_source_for_gromacs": "amber_restart" if args.compare_at_amber_coordinates else "gromacs_gro",
        "restored_source_pairs_nb": restored_pairs,
        "exception_periodic_boundaries": args.restore_source_pairs_nb,
        "openmm_ewald_error_tolerance": next(force.getEwaldErrorTolerance() for force in second.getForces() if isinstance(force, mm.NonbondedForce)),
        "dispersion_correction_enabled": not args.no_dispersion_correction,
        "gromacs_openmm_energy_kj_mol": first_energy,
        "amber_openmm_energy_kj_mol": second_energy,
        "amber_openmm_components_kj_mol": components,
        "amber_openmm_energy_without_dispersion_correction_kj_mol": no_dispersion_energy,
        "energy_difference_kj_mol": second_energy - first_energy,
        "force_component_rms_difference_kj_mol_nm": float(np.sqrt(np.mean(delta * delta))),
        "max_atom_force_difference_kj_mol_nm": float(np.max(np.linalg.norm(delta, axis=1))),
        "note": "One static configuration; the GROMACS source includes rigid water. It does not validate an ensemble or membrane dynamics.",
    }
    if args.gumol_snapshot:
        with open(args.gumol_snapshot, encoding="utf8") as snapshot:
            header = snapshot.readline().split()
            if len(header) != 2 or header[0] != "energy_kj_mol":
                raise ValueError("invalid Gumol energy header")
            gumol_energy = float(header[1])
            gumol_forces = np.loadtxt(snapshot)
        if gumol_forces.shape != second_forces.shape:
            raise ValueError("Gumol and OpenMM force arrays differ in shape")
        difference = gumol_forces - second_forces
        result["gumol_energy_kj_mol"] = gumol_energy
        result["gumol_minus_amber_openmm_energy_kj_mol"] = gumol_energy - second_energy
        result["gumol_force_component_rms_difference_kj_mol_nm"] = float(np.sqrt(np.mean(difference * difference)))
        result["gumol_max_atom_force_difference_kj_mol_nm"] = float(np.max(np.linalg.norm(difference, axis=1)))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
