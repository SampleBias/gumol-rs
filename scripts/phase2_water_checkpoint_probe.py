#!/usr/bin/env python3
"""Compare a CPU water continuation before and after an OpenMM checkpoint."""
import json
import numpy as np
import openmm as mm
from openmm import app, unit

import phase2
import phase2_ensemble
import phase2_matched_water_ensemble as study


def main():
    protocol = phase2.load_json(study.PROTOCOL.read_text())
    _, grid = study.prerequisites(protocol)
    system = phase2_ensemble.reference_system(study.FIXTURE, 'CPU', constrained=True, pme_settings=grid)
    barostat = mm.MonteCarloBarostat(1*unit.bar, 303.15*unit.kelvin, 25)
    barostat.setRandomNumberSeed(20270113)
    system.addForce(barostat)
    integrator = mm.LangevinMiddleIntegrator(303.15*unit.kelvin, 10/unit.picosecond, .001*unit.picoseconds)
    integrator.setConstraintTolerance(1e-9)
    integrator.setRandomNumberSeed(20270112)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('CPU'), {'Threads': '1'})
    restart = app.AmberInpcrdFile(str(study.FIXTURE/'tip3p.inpcrd'))
    context.setPeriodicBoxVectors(*restart.boxVectors)
    context.setPositions(restart.positions)
    context.applyConstraints(1e-9)
    context.setVelocitiesToTemperature(303.15*unit.kelvin, 20270111)
    context.applyVelocityConstraints(1e-9)
    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(342)])
    def project():
        velocities = np.array(context.getState(getVelocities=True).getVelocities(asNumpy=True)
                              .value_in_unit(unit.nanometer/unit.picosecond))
        velocities -= np.sum(masses[:, None]*velocities, axis=0)/np.sum(masses)
        context.setVelocities(velocities*unit.nanometer/unit.picosecond)
        return velocities
    velocities = project()
    kinetic = .5*np.sum(masses[:, None]*velocities**2)
    velocities *= np.sqrt(303.15/(2*kinetic/(681*.00831446261815324)))
    context.setVelocities(velocities*unit.nanometer/unit.picosecond)
    def advance(steps):
        for _ in range(steps):
            integrator.step(1)
            project()
    def state():
        value = context.getState(getPositions=True, getVelocities=True, getForces=True, getEnergy=True)
        return {'positions': np.array(value.getPositions(asNumpy=True).value_in_unit(unit.nanometer)),
                'velocities': np.array(value.getVelocities(asNumpy=True).value_in_unit(unit.nanometer/unit.picosecond)),
                'forces': np.array(value.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)),
                'box': np.array(value.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)),
                'energy': value.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)}
    advance(100)
    checkpoint = context.createCheckpoint()
    expected = {0: state()}
    for step in range(1, 101):
        advance(1)
        if step in (1, 25, 50, 100):
            expected[step] = state()
    context.loadCheckpoint(checkpoint)
    actual = {0: state()}
    for step in range(1, 101):
        advance(1)
        if step in (1, 25, 50, 100):
            actual[step] = state()
    errors = {step: {k: float(np.max(np.abs(expected[step][k]-actual[step][k])))
                     for k in expected[step]} for step in expected}
    report = {'status': 'split_exact' if all(max(e.values()) == 0 for e in errors.values()) else 'split_differs',
              'checkpoint_bytes': len(checkpoint), 'errors_by_step': errors,
              'scope': 'One 100-step split and 100-step continuation on the local CPU platform.'}
    print(json.dumps(report, allow_nan=False))
    return int(report['status'] != 'split_exact')


if __name__ == '__main__':
    raise SystemExit(main())
