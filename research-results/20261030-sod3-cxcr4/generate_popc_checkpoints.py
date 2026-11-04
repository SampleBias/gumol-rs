#!/usr/bin/env python3
"""Generate two short POPC diagnostic configurations with OpenMM.

The frames are correlated and are not equilibrated production data. They are
used only to compare forces at additional coordinates.
"""

import argparse
import hashlib
import json
from pathlib import Path

import openmm as mm
from openmm import app, unit
from parmed.amber import Rst7
from audit_popc_topology import constraints


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("amber_top", type=Path)
    parser.add_argument("amber_crd", type=Path)
    parser.add_argument("gromacs_top", type=Path)
    parser.add_argument("gromacs_gro", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    targets = [args.output_dir / f"frame-{step}.inpcrd" for step in (100, 200)]
    if any(path.exists() for path in targets):
        raise FileExistsError("checkpoint output already exists; choose a new output directory")

    topology = app.AmberPrmtopFile(str(args.amber_top))
    coordinates = app.AmberInpcrdFile(str(args.amber_crd))
    system = topology.createSystem(nonbondedMethod=app.PME,
                                   nonbondedCutoff=1 * unit.nanometer,
                                   constraints=app.HBonds, rigidWater=True)
    gro = app.GromacsGroFile(str(args.gromacs_gro))
    gromacs = app.GromacsTopFile(str(args.gromacs_top), periodicBoxVectors=gro.getPeriodicBoxVectors())
    source_system = gromacs.createSystem(nonbondedMethod=app.PME,
                                         nonbondedCutoff=1 * unit.nanometer,
                                         constraints=app.HBonds, rigidWater=True)
    original_constraints = constraints(source_system)
    converted_constraints = constraints(system)
    if converted_constraints.keys() - original_constraints.keys():
        raise ValueError("converted topology has unexpected constraints")
    if any(abs(original_constraints[key] - distance) > 1e-10
           for key, distance in converted_constraints.items()):
        raise ValueError("common constraint targets differ")
    atoms = list(topology.topology.atoms())
    restored = original_constraints.keys() - converted_constraints.keys()
    for i, j in sorted(restored):
        left, right = atoms[i], atoms[j]
        if (left.residue != right.residue or left.residue.name != "HOH"
                or left.element != app.element.hydrogen or right.element != app.element.hydrogen):
            raise ValueError(f"unexpected missing constraint {i}, {j}")
        system.addConstraint(i, j, original_constraints[(i, j)] * unit.nanometer)
    if len(restored) != 5120:
        raise ValueError(f"expected 5120 missing water H-H constraints, got {len(restored)}")
    nonbonded = [force for force in system.getForces() if isinstance(force, mm.NonbondedForce)]
    if len(nonbonded) != 1:
        raise ValueError("expected one NonbondedForce")
    nonbonded[0].setUseDispersionCorrection(False)
    nonbonded[0].setEwaldErrorTolerance(1e-6)
    integrator = mm.LangevinMiddleIntegrator(303 * unit.kelvin, 1 / unit.picosecond,
                                             0.002 * unit.picoseconds)
    integrator.setRandomNumberSeed(20261104)
    integrator.setConstraintTolerance(1e-6)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName("CPU"), {"Threads": "4"})
    context.setPeriodicBoxVectors(*coordinates.boxVectors)
    context.setPositions(coordinates.positions)
    context.applyConstraints(1e-6)
    context.setVelocitiesToTemperature(303 * unit.kelvin, 20261105)
    frames = []
    for step, target in zip((100, 200), targets):
        integrator.step(100)
        state = context.getState(getPositions=True, getEnergy=True, enforcePeriodicBox=True)
        restart = Rst7.open(str(args.amber_crd))
        restart.coordinates = state.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        restart.vels = None
        restart.write(str(target))
        frames.append({"step": step, "time_fs": step * 2, "file": str(target),
                       "sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
                       "potential_energy_kj_mol": state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)})
    print(json.dumps({"scope": "Short correlated diagnostic configurations, not production",
                      "generator": "OpenMM CPU LangevinMiddle", "threads": 4,
                      "amber_topology_sha256": hashlib.sha256(args.amber_top.read_bytes()).hexdigest(),
                      "initial_coordinates_sha256": hashlib.sha256(args.amber_crd.read_bytes()).hexdigest(),
                      "gromacs_topology_sha256": hashlib.sha256(args.gromacs_top.read_bytes()).hexdigest(),
                      "temperature_K": 303, "friction_per_ps": 1, "timestep_fs": 2,
                      "integrator_seed": 20261104, "velocity_seed": 20261105,
                      "constraint_tolerance": 1e-6, "constraints": system.getNumConstraints(),
                      "water_hh_constraints_restored_from_gromacs": len(restored),
                      "pme_error_tolerance": 1e-6,
                      "dispersion_correction": False, "frames": frames}, indent=2))


if __name__ == "__main__":
    main()
