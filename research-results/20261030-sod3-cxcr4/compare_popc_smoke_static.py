#!/usr/bin/env python3
"""Exploratory static energy/force comparison of one POPC patch configuration."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('gumol_snapshot', type=Path)
    parser.add_argument('--ewald-tolerance', type=float, default=1e-5)
    args = parser.parse_args()
    if not 0 < args.ewald_tolerance < 1:
        parser.error('Ewald tolerance must be between zero and one')
    fixture = json.loads((args.fixture/'fixture.json').read_text())
    top, crd = args.fixture/'popc-smoke.prmtop', args.fixture/'popc-smoke.inpcrd'
    if sha(top) != fixture['topology_sha256'] or sha(crd) != fixture['coordinates_sha256']:
        raise ValueError('fixture files differ from manifest')
    system = app.AmberPrmtopFile(str(top)).createSystem(
        nonbondedMethod=app.Ewald, nonbondedCutoff=1 * unit.nanometer,
        constraints=None, rigidWater=False, ewaldErrorTolerance=args.ewald_tolerance)
    force = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    force.setUseDispersionCorrection(False)
    force.setExceptionsUsePeriodicBoundaryConditions(True)
    for i, item in enumerate(system.getForces()):
        item.setForceGroup(i)
    integrator = mm.VerletIntegrator(0.001 * unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('CPU'), {'Threads': '1'})
    context.setPositions(app.AmberInpcrdFile(str(crd)).positions)
    state = context.getState(getEnergy=True, getForces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    components = {type(item).__name__: context.getState(getEnergy=True, groups=1 << i)
                  .getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
                  for i, item in enumerate(system.getForces())}
    forces = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer))
    with args.gumol_snapshot.open() as file:
        label, value = file.readline().split()
        if label != 'energy_kj_mol':
            raise ValueError('invalid Gumol snapshot header')
        gumol_energy = float(value)
        gumol_forces = np.loadtxt(file)
    if gumol_forces.shape != forces.shape or not np.all(np.isfinite(gumol_forces)) or not np.all(np.isfinite(forces)):
        raise ValueError('invalid force arrays')
    delta = gumol_forces - forces
    print(json.dumps({'kind': 'exploratory-popc-static-comparison', 'atoms': len(forces),
          'scope': 'same Amber input; fixed single configuration; no independent import or dynamics validation',
          'topology_sha256': sha(top), 'coordinates_sha256': sha(crd), 'gumol_snapshot_sha256': sha(args.gumol_snapshot),
          'openmm_version': mm.version.version, 'reference': 'OpenMM CPU single-thread direct Ewald, 1 nm cutoff, periodic exceptions, no dispersion correction',
          'openmm_ewald_tolerance': args.ewald_tolerance,
          'openmm_energy_components_kj_mol': components,
          'openmm_energy_kj_mol': energy, 'gumol_energy_kj_mol': gumol_energy,
          'energy_difference_kj_mol': gumol_energy-energy,
          'force_component_rms_difference_kj_mol_nm': float(np.sqrt(np.mean(delta**2))),
          'max_atom_force_difference_kj_mol_nm': float(np.max(np.linalg.norm(delta, axis=1)))}, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
