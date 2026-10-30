#!/usr/bin/env python3
"""Diagnostic comparison of the downloaded POPC system and its Amber conversion.

This compares one configuration, not an ensemble or a validation of Gumol.
Run with the OpenMM environment after the paths supplied below are populated.
"""

import argparse
import json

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
    args = parser.parse_args()
    gro = app.GromacsGroFile(args.gromacs_gro)
    top = app.GromacsTopFile(args.gromacs_top, periodicBoxVectors=gro.getPeriodicBoxVectors())
    amber = app.AmberPrmtopFile(args.amber_top)
    restart = app.AmberInpcrdFile(args.amber_crd)
    opts = dict(nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometers, constraints=None, rigidWater=False)
    first = top.createSystem(**opts)
    second = amber.createSystem(**opts)
    first_energy, first_forces, _ = evaluate(first, gro.positions, gro.getPeriodicBoxVectors())
    second_energy, second_forces, components = evaluate(second, restart.positions, restart.boxVectors)
    for force in second.getForces():
        if isinstance(force, mm.NonbondedForce):
            force.setUseDispersionCorrection(False)
    no_dispersion_energy, _, _ = evaluate(second, restart.positions, restart.boxVectors)
    delta = second_forces - first_forces
    result = {
        "atoms": len(first_forces),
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
