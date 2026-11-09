#!/usr/bin/env python3
"""Validate a finite-strain cutoff-jump correction on synthetic systems."""
import json
import math
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit

import fullstep_pressure_reference as prior
import validate_ewald_charge_virial as base

GATE = base.GATE
PROTOCOL = GATE/'EWALD_LJ_BASELINE_CORRECTION_PROTOCOL.md'
PRIOR = GATE/'ewald-lj-cutoff-correction.json'
REPORT = GATE/'ewald-lj-baseline-correction.json'
CUTOFF = 1.
TOLERANCE = 1e-10
COULOMB = 138.935456
ALPHA = math.sqrt(-math.log(2*TOLERANCE))/CUTOFF
BOX = np.array([3., 3.2, 3.4])
CHARGES = (.5, -.5)
SIGMAS = (.3, .3)
EPSILONS = (.4, .4)


def pair_energy(distance, qi, qj, sigma_i, sigma_j, epsilon_i, epsilon_j):
    if not math.isfinite(distance) or distance <= 0 or min(epsilon_i, epsilon_j) < 0:
        raise ValueError('invalid pair parameters')
    sigma = (sigma_i+sigma_j)/2
    epsilon = math.sqrt(epsilon_i*epsilon_j)
    s6 = (sigma/distance)**6
    return 4*epsilon*(s6*s6-s6)+COULOMB*qi*qj*math.erfc(ALPHA*distance)/distance


def correct_difference(plus_energy, minus_energy, baseline_inside, plus_inside, minus_inside, plus_pair, minus_pair):
    return (plus_energy-minus_energy + (int(baseline_inside)-int(plus_inside))*plus_pair
            - (int(baseline_inside)-int(minus_inside))*minus_pair)


def minimum_distance(positions, box):
    delta = positions[0]-positions[1]
    delta -= box*np.rint(delta/box)
    if np.any(np.abs(np.abs(delta)-box/2) < 1e-9):
        raise ValueError('ambiguous periodic image')
    return float(np.linalg.norm(delta))


def context():
    system = mm.System()
    for _ in range(2):
        system.addParticle(12.*unit.dalton)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(BOX[0], 0., 0.), mm.Vec3(0., BOX[1], 0.), mm.Vec3(0., 0., BOX[2]))
    force = mm.NonbondedForce()
    force.setNonbondedMethod(mm.NonbondedForce.Ewald)
    force.setCutoffDistance(CUTOFF*unit.nanometer)
    force.setEwaldErrorTolerance(TOLERANCE)
    force.setUseDispersionCorrection(False)
    force.setUseSwitchingFunction(False)
    for charge, sigma, epsilon in zip(CHARGES, SIGMAS, EPSILONS):
        force.addParticle(charge, sigma, epsilon)
    system.addForce(force)
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    ctx = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    return system, integrator, ctx


def measure(ctx, positions, epsilon):
    baseline_distance = minimum_distance(positions, BOX)
    if abs(baseline_distance-CUTOFF) <= 1e-12:
        raise ValueError('baseline pair is indistinguishable from cutoff')
    baseline_inside = baseline_distance < CUTOFF
    energies, distances, volumes = [], [], []
    for sign in (1., -1.):
        q, box = positions.copy(), BOX.copy()
        q[:, 0] *= 1+sign*epsilon
        box[0] *= 1+sign*epsilon
        ctx.setPeriodicBoxVectors(mm.Vec3(box[0], 0., 0.)*unit.nanometer,
                                  mm.Vec3(0., box[1], 0.)*unit.nanometer,
                                  mm.Vec3(0., 0., box[2])*unit.nanometer)
        ctx.setPositions(q*unit.nanometer)
        energy = float(ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        distance = minimum_distance(q, box)
        if not math.isfinite(energy) or not math.isfinite(distance):
            raise ValueError('nonfinite endpoint')
        energies.append(energy)
        distances.append(distance)
        volumes.append(float(np.prod(box)))
    inside = [r < CUTOFF for r in distances]
    pair = [pair_energy(r, *CHARGES, *SIGMAS, *EPSILONS) for r in distances]
    raw = energies[0]-energies[1]
    corrected = correct_difference(energies[0], energies[1], baseline_inside, *inside, *pair)
    reverse = correct_difference(energies[1], energies[0], baseline_inside, inside[1], inside[0], pair[1], pair[0])
    if abs(corrected+reverse) > 1e-12:
        raise ValueError('reversing endpoints changed correction')
    ctx.setPeriodicBoxVectors(mm.Vec3(BOX[0], 0., 0.)*unit.nanometer,
                              mm.Vec3(0., BOX[1], 0.)*unit.nanometer,
                              mm.Vec3(0., 0., BOX[2])*unit.nanometer)
    ctx.setPositions(positions*unit.nanometer)
    saved = ctx.getState(getPositions=True)
    restored = np.asarray(saved.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    restored_box = np.asarray(saved.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer))
    if np.max(np.abs(restored-positions)) > 1e-14 or np.max(np.abs(restored_box-np.diag(BOX))) > 1e-14:
        raise ValueError('reference state was not restored')
    denominator = volumes[0]-volumes[1]
    return {'epsilon': epsilon, 'baseline_inside': baseline_inside,
            'energies_kj_mol': energies, 'distances_nm': distances,
            'inside': inside, 'pair_energies_kj_mol': pair, 'raw_difference_kj_mol': raw,
            'corrected_difference_kj_mol': corrected,
            'raw_pressure_bar': -raw/denominator*prior.CONVERSION,
            'corrected_pressure_bar': -corrected/denominator*prior.CONVERSION}


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    old = json.loads(PRIOR.read_text())
    if old['status'] != 'passed' or old['cases'][1]['errors']['corrected_bar'][0] < .003:
        raise ValueError('expected earlier outside-cutoff bias')
    paths = [PROTOCOL, PRIOR, Path(__file__).resolve(), Path(prior.__file__).resolve(),
             Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve()]
    pins = {str(path): base.sha(path) for path in paths}
    report = {'schema_version': 1, 'kind': 'ewald-lj-cutoff-correction', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version,
              'parameters': {'coulomb_kj_mol_nm_e2': COULOMB, 'alpha_per_nm': ALPHA,
                             'charges_e': CHARGES, 'sigmas_nm': SIGMAS, 'epsilons_kj_mol': EPSILONS,
                             'box_nm': BOX.tolist(), 'cutoff_nm': CUTOFF, 'ewald_accuracy': TOLERANCE},
              'cases': [], 'failure': None,
              'limitations': 'Synthetic pair cutoff-jump test; no POPC or production validation.'}
    try:
        for offset in (-5e-7, 5e-7):
            positions = np.array([[.5, 1., 1.], [1.5+offset, 1., 1.]])
            system, integrator, ctx = context()
            values = [measure(ctx, positions, epsilon) for epsilon in (1e-4, 5e-5, 1e-8, 5e-9)]
            reference = values[-1]['raw_pressure_bar']
            no_crossing = all(v['inside'][0] == v['inside'][1] for v in values[2:])
            crossing = all(v['inside'][0] != v['inside'][1] for v in values[:2])
            errors = {'reference_convergence_bar': abs(values[2]['raw_pressure_bar']-reference),
                      'corrected_bar': [abs(v['corrected_pressure_bar']-reference) for v in values[:2]],
                      'uncorrected_bar': [abs(v['raw_pressure_bar']-reference) for v in values[:2]]}
            passed = bool(crossing and no_crossing and errors['reference_convergence_bar'] < 1e-4 and
                          max(errors['corrected_bar']) < 2e-4 and min(errors['uncorrected_bar']) > .1)
            report['cases'].append({'offset_nm': offset, 'values': values, 'errors': errors, 'passed': passed})
            print(json.dumps({'offset_nm': offset, 'passed': passed, 'errors': errors}), flush=True)
        if any(base.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input changed during synthetic reference')
        report['status'] = 'passed' if len(report['cases']) == 2 and all(c['passed'] for c in report['cases']) else 'failed'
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
