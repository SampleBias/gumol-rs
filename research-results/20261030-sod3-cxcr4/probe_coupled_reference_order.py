#!/usr/bin/env python3
"""Probe constraint insertion order and platform on a matched branched state."""
from itertools import permutations
import json
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit

import diagnose_coupled_projection as followup
import fullstep_pressure_reference as prior
import validate_coupled_constraint_pressure as coupled

GATE = coupled.GATE
PROTOCOL = GATE / 'COUPLED_REFERENCE_ORDER_PROTOCOL.md'
REPORT = GATE / 'coupled-reference-order.json'


class PlatformProjector:
    def __init__(self, masses, bonds, platform):
        self.system = mm.System()
        for mass in masses:
            self.system.addParticle(float(mass) * unit.dalton)
        for i, j, length in bonds:
            self.system.addConstraint(i, j, length * unit.nanometer)
        self.integrator = mm.VerletIntegrator(.001 * unit.picoseconds)
        self.context = mm.Context(self.system, self.integrator,
                                  mm.Platform.getPlatformByName(platform))

    def positions(self, trial):
        self.context.setPositions(trial * unit.nanometer)
        self.context.applyConstraints(1e-12)
        return np.asarray(self.context.getState(getPositions=True).getPositions(
            asNumpy=True).value_in_unit(unit.nanometer))

    def velocities(self, q, trial):
        self.context.setPositions(q * unit.nanometer)
        self.context.setVelocities(trial * unit.nanometer / unit.picosecond)
        self.context.applyVelocityConstraints(1e-12)
        return np.asarray(self.context.getState(getVelocities=True).getVelocities(
            asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond))


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    original = json.loads(followup.REPORT.read_text())
    if original['status'] != 'passed' or not all(
        not s['openmm']['passed'] for s in original['cases'][0]['stages']
    ):
        raise ValueError('expected recorded light-center stage failures')
    files = [PROTOCOL, followup.REPORT, Path(__file__).resolve(),
             Path(followup.__file__).resolve(), Path(coupled.__file__).resolve(),
             Path(prior.__file__).resolve(), Path(mm._openmm.__file__).resolve()]
    pins = {str(p): coupled.sha(p) for p in files}
    masses = np.asarray(followup.MASSES[0])
    bonds = [(i, j, float(np.float32(np.linalg.norm(coupled.TEMPLATE[i] - coupled.TEMPLATE[j]))))
             for i, j in coupled.TOPOLOGIES['branch']]
    box, h = prior.CELLS[0], .001
    center = np.sum(masses[:, None] * coupled.TEMPLATE, axis=0) / masses.sum()
    initial = np.array([box[0] - .04, .31 * box[1], .45 * box[2]]) + coupled.TEMPLATE - center
    whole = prior.whole_from_wrapped(np.mod(initial, box), box)
    dense = coupled.DenseProjector(masses, bonds)
    q0 = dense.positions(whole)
    v0 = dense.velocities(q0, coupled.RAW_V)
    velocity_trial = v0 + .5 * h * coupled.FORCE / masses[:, None]
    velocity = dense.velocities(q0, velocity_trial)
    drift_trial = q0 + h * velocity
    drift = dense.positions(drift_trial)
    available = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    report = {'schema_version': 1, 'kind': 'coupled-reference-order-probe',
              'status': 'incomplete', 'input_sha256': pins, 'openmm_version': mm.version.version,
              'available_platforms': available, 'platforms': [], 'failure': None,
              'limitations': 'Matched single stages only; no pressure, ensemble or production validation.'}
    try:
        for platform in ('Reference', 'CPU'):
            platform_result = {'name': platform, 'available': platform in available, 'cases': []}
            report['platforms'].append(platform_result)
            if platform not in available:
                continue
            for order in permutations(range(3)):
                ordered = [bonds[i] for i in order]
                projector = PlatformProjector(masses, ordered, platform)
                first = followup.openmm_result('velocity', projector, q0, velocity_trial,
                                               velocity, masses, bonds)
                drift_result = followup.openmm_result('position', projector, None, drift_trial,
                                                      drift, masses, bonds)
                platform_result['cases'].append({'constraint_order': list(order),
                                                  'first_velocity': first,
                                                  'drift_position': drift_result})
                del projector
        if any(coupled.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input changed during probe')
        report['status'] = 'complete'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps(report, indent=2))
    if report['status'] != 'complete':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
