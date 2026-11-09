#!/usr/bin/env python3
"""Compare a synthetic molecular-pressure calculation with OpenMM Reference."""
import json
import math
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit

import fullstep_pressure_reference as prior
import validate_coupled_constraint_pressure as coupled

GATE = coupled.GATE
PROTOCOL = GATE/'MOLECULAR_PRESSURE_REFERENCE_PROTOCOL.md'
REPORT = GATE/'molecular-pressure-reference.json'
MASSES = np.array([12., 1., 1., 1., 12.])
GROUPS = ((0, 1, 2, 3), (4,))
LENGTH = float(np.float32(.109))
TEMPLATE = np.array([[0., 0., 0.], [LENGTH, 0., 0.],
                     [-LENGTH/3, LENGTH*math.sqrt(8.)/3, 0.],
                     [-LENGTH/3, -LENGTH*math.sqrt(2.)/3, LENGTH*math.sqrt(6.)/3],
                     [.33, .14, .08]])
ROTATIONS = (np.eye(3), np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]]),
             np.array([[0., 0., 1.], [0., 1., 0.], [-1., 0., 0.]]))
BOXES = (np.array([3.1, 3.3, 8.]), np.array([3.6, 4., 3.4]), np.array([4.2, 3.7, 3.5]))
VELOCITIES = np.array([[.19, .04, -.08], [.07, -.11, .03], [-.15, .06, .11],
                       [.04, -.08, -.02], [.03, .02, -.04]])


def minimum_image(vector, box):
    fractional = vector/box
    if np.any(np.abs(np.abs(fractional-np.rint(fractional))-.5) < 1e-8):
        raise ValueError('ambiguous half-cell image')
    return vector-box*np.rint(fractional)


def lj(q, box):
    r = minimum_image(q[0]-q[4], box)
    distance = float(np.linalg.norm(r))
    if not math.isfinite(distance) or distance < .1 or abs(distance-.8) < .05 or distance >= .8:
        raise ValueError('invalid or cutoff-adjacent pair')
    s6 = (.3/distance)**6
    energy = 4*.4*(s6*s6-s6)
    force = 24*.4*(2*s6*s6-s6)*r/(distance*distance)
    return energy, force


def molecular_kinetic(v):
    return sum((np.sum(MASSES[list(group), None]*v[list(group)], axis=0)**2)/MASSES[list(group)].sum()
               for group in GROUPS)


def analytic_pressure(q, v, box, atomic=False):
    _, force = lj(q, box)
    if atomic:
        kinetic = np.sum(MASSES[:, None]*v*v, axis=0)
        relative = minimum_image(q[0]-q[4], box)
    else:
        kinetic = molecular_kinetic(v)
        relative = minimum_image(np.mean(q[:4], axis=0)-q[4], box)
    return (kinetic+relative*force)/np.prod(box)*prior.CONVERSION


def scaled(q, box, axis, epsilon):
    result = q.copy()
    for group in GROUPS:
        centroid = np.mean(q[list(group)], axis=0)
        result[list(group), axis] += epsilon*centroid[axis]
    changed = box.copy()
    changed[axis] *= 1+epsilon
    return result, changed


def finite_pressure(q, v, box, epsilon):
    result = []
    for axis in range(3):
        plus_q, plus_box = scaled(q, box, axis, epsilon)
        minus_q, minus_box = scaled(q, box, axis, -epsilon)
        eplus, _ = lj(plus_q, plus_box)
        eminus, _ = lj(minus_q, minus_box)
        p = molecular_kinetic(v)[axis]/np.prod(box) - (eplus-eminus)/(np.prod(plus_box)-np.prod(minus_box))
        result.append(p*prior.CONVERSION)
    return np.array(result)


def context(q, v, box):
    system = mm.System()
    for mass in MASSES:
        system.addParticle(float(mass)*unit.dalton)
    for i in (1, 2, 3):
        system.addConstraint(0, i, LENGTH*unit.nanometer)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(box[0], 0., 0.), mm.Vec3(0., box[1], 0.), mm.Vec3(0., 0., box[2]))
    force = mm.CustomNonbondedForce('4*epsilon*((sigma/r)^12-(sigma/r)^6);sigma=0.3;epsilon=0.4')
    force.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    force.setCutoffDistance(.8*unit.nanometer)
    force.setUseLongRangeCorrection(False)
    for _ in MASSES:
        force.addParticle([])
    force.addInteractionGroup({0}, {4})
    system.addForce(force)
    barostat = mm.MonteCarloAnisotropicBarostat(mm.Vec3(1., 1., 1.)*unit.bar, 300*unit.kelvin,
                                                 True, True, True, 0, True)
    system.addForce(barostat)
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    ctx = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    ctx.setPositions(q*unit.nanometer)
    ctx.setVelocities(v*unit.nanometer/unit.picosecond)
    ctx.applyVelocityConstraints(1e-12)
    groups = tuple(tuple(group) for group in ctx.getMolecules())
    if groups != GROUPS:
        raise ValueError(f'unexpected reference molecule grouping: {groups}')
    return system, integrator, barostat, ctx


def vector_pressure(barostat, ctx):
    p = barostat.computeCurrentPressure(ctx)
    result = np.asarray(p.value_in_unit(unit.bar), dtype=float)
    if result.shape != (3,) or not np.isfinite(result).all():
        raise ValueError('invalid reference pressure')
    return result


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    files = [PROTOCOL, Path(__file__).resolve(), Path(prior.__file__).resolve(),
             Path(coupled.__file__).resolve(), Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve()]
    pins = {str(p): coupled.sha(p) for p in files}
    report = {'schema_version': 1, 'kind': 'molecular-pressure-reference', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version, 'numpy_version': np.__version__,
              'cases': [], 'failure': None,
              'limitations': 'Static synthetic test; no Gumol barostat, thermostat, ensemble or membrane validation.'}
    try:
        for i, (rotation, box) in enumerate(zip(ROTATIONS, BOXES)):
            center = np.array([box[0]-.04, .31*box[1], .45*box[2]])
            q = TEMPLATE@rotation.T+center
            velocity = VELOCITIES@rotation.T
            system, integrator, barostat, ctx = context(q, velocity, box)
            v = np.asarray(ctx.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(unit.nanometer/unit.picosecond))
            analytic = analytic_pressure(q, v, box)
            reference = vector_pressure(barostat, ctx)
            finite = [finite_pressure(q, v, box, eps) for eps in (1e-4, 1e-5)]
            atomic = analytic_pressure(q, v, box, atomic=True)
            translated = q.copy()
            translated[:4, 0] -= box[0]
            ctx.setPositions(translated*unit.nanometer)
            image_ref = vector_pressure(barostat, ctx)
            image_analytic = analytic_pressure(translated, v, box)
            errors = {'openmm_bar': float(np.max(np.abs(analytic-reference))),
                      'finite_1e-4_bar': float(np.max(np.abs(analytic-finite[0]))),
                      'finite_1e-5_bar': float(np.max(np.abs(analytic-finite[1]))),
                      'openmm_image_bar': float(np.max(np.abs(reference-image_ref))),
                      'analytic_image_bar': float(np.max(np.abs(analytic-image_analytic))),
                      'atomic_negative_control_bar': float(np.max(np.abs(analytic-atomic)))}
            passed = bool(errors['openmm_bar'] < 1e-4 and errors['finite_1e-4_bar'] < 1e-5 and
                          errors['finite_1e-5_bar'] < 1e-5 and errors['openmm_image_bar'] < 1e-4 and
                          errors['analytic_image_bar'] < 1e-4 and errors['atomic_negative_control_bar'] > 1e-3)
            report['cases'].append({'index': i, 'box_nm': box.tolist(), 'positions_nm': q.tolist(),
                'projected_velocities_nm_ps': v.tolist(), 'molecular_pressure_bar': analytic.tolist(),
                'reference_pressure_bar': reference.tolist(), 'atomic_pressure_bar': atomic.tolist(),
                'errors': errors, 'passed': passed})
            print(json.dumps({'case': i, 'passed': passed, 'errors': errors}), flush=True)
            del ctx, integrator, barostat, system
        if any(coupled.sha(Path(p)) != digest for p, digest in pins.items()):
            raise ValueError('input changed during calculation')
        report['status'] = 'passed' if len(report['cases']) == 3 and all(c['passed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
