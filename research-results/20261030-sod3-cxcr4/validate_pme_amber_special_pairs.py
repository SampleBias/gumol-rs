#!/usr/bin/env python3
"""Compare experimental Amber PME special pairs with independent references."""
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import openmm as mm
from openmm import unit

import prepare_pme_amber_pairs_candidate as prepare
import validate_ewald_charge_virial as base
import validate_phase02_amber_ewald_pairs as pairs
import validate_phase02_amber_lj as lj

GATE = base.GATE
PROTOCOL = GATE/'PME_AMBER_SPECIAL_PAIRS_PROTOCOL.md'
REPORT = GATE/'pme-amber-special-pairs.json'
BINARY = Path('/tmp/gumol-phase2-pme-amber-order6-target/release/examples/phase2_pme_virial')
FIXTURE = pairs.FIXTURE
GROMACS = pairs.GATE/'amber-ewald-pairs-post-repair.json'
BOX = np.array([40., 40., 40.])
EXCLUDED = ((0, 1), (1, 2), (2, 3), (3, 4), (0, 2), (1, 3), (2, 4), (0, 4))
SCALED = ((0, 3), (1, 4))


def reference(xyz, box, charges, scee, tolerance):
    system = mm.System()
    for _ in charges:
        system.addParticle(12.)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(box[0]/10, 0, 0),
                                       mm.Vec3(0, box[1]/10, 0),
                                       mm.Vec3(0, 0, box[2]/10))
    force = mm.NonbondedForce()
    force.setNonbondedMethod(mm.NonbondedForce.Ewald)
    force.setCutoffDistance(1*unit.nanometer)
    force.setEwaldErrorTolerance(tolerance)
    force.setUseDispersionCorrection(False)
    for q in charges:
        force.addParticle(float(q), .3, 0.)
    for i, j in EXCLUDED:
        force.addException(i, j, 0., .3, 0.)
    for i, j in SCALED:
        force.addException(i, j, float(charges[i]*charges[j]/scee), .3, 0.)
    system.addForce(force)
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    context.setPositions(xyz/10 * unit.nanometer)
    state = context.getState(getEnergy=True, getForces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
    return float(energy), np.asarray(forces)


def force_check(actual, expected):
    error = np.abs(actual-expected)
    limits = .01 + 1e-4*np.abs(expected)
    return {'passed': bool(np.all(error <= limits)), 'max_absolute_error': float(np.max(error)),
            'components_over_limit': int(np.count_nonzero(error > limits)),
            'signed_delta': (actual-expected).tolist()}


def energy_change(actual, actual0, expected, expected0):
    delta, reference_delta = actual-actual0, expected-expected0
    error = abs(delta-reference_delta)
    limit = .01 + 1e-5*abs(reference_delta)
    return {'candidate_delta': delta, 'reference_delta': reference_delta,
            'absolute_error': error, 'limit': limit, 'passed': bool(error <= limit)}


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    fixture, historic = json.loads(FIXTURE.read_text()), json.loads(GROMACS.read_text())
    if (historic['status'] != 'passed' or historic['result']['status'] != 'passed' or
            fixture['scee'] != [1.2, 2.0] or fixture['charges_e'] != [.4, -.3, .2, -.4, .3, -.2] or
            len(fixture['frames_nm']) != 4):
        raise ValueError('reference fixture or historical result differs')
    if historic['input_sha256'].get(str(FIXTURE.relative_to(base.ROOT))) != base.sha(FIXTURE):
        raise ValueError('historical GROMACS result used a different fixture')
    if [case['scee'] for case in historic['result']['cases']] != fixture['scee']:
        raise ValueError('historical GROMACS scaling cases differ')
    if (prepare.DEST/prepare.REL).read_text() != prepare.modified((prepare.SOURCE/prepare.REL).read_text()):
        raise ValueError('import candidate differs from declared patch')
    for rel in ('gumol-core/src/energy/global/ewald.rs', 'gumol-core/src/energy/global/pme.rs',
                'examples/phase2_pme_virial.rs'):
        if base.sha(prepare.DEST/rel) != base.sha(prepare.SOURCE/rel):
            raise ValueError('candidate source changed beyond import order')
    paths = [BINARY, FIXTURE, GROMACS, PROTOCOL, prepare.PATCH, prepare.DEST/prepare.REL,
             prepare.DEST/'gumol-core/src/energy/global/ewald.rs',
             prepare.DEST/'gumol-core/src/energy/global/pme.rs', prepare.DEST/prepare.EXAMPLE,
             Path(__file__).resolve(), Path(prepare.__file__).resolve(), Path(base.__file__).resolve(),
             Path(pairs.__file__).resolve(), Path(lj.__file__).resolve()]
    pins = {str(p): base.sha(p) for p in paths}
    charges = np.asarray(fixture['charges_e'])
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    report = {'schema_version': 1, 'kind': 'experimental-amber-pme-special-pairs',
              'status': 'incomplete', 'input_sha256': pins, 'openmm_version': mm.version.version,
              'reference_exception_pairs_zero_based': {'excluded': EXCLUDED, 'scaled': SCALED},
              'cases': [], 'negative_controls': [], 'failure': None,
              'limitations': 'Reused neutral synthetic Amber fixture; experimental order-6 import; no production validation.'}
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-pme-amber-special-pairs-') as temp:
            top, crd = Path(temp)/'fixture.prmtop', Path(temp)/'fixture.inpcrd'

            def evaluate(top_text, frame_nm):
                top.write_text(top_text)
                crd.write_text(lj.inpcrd(frame_nm))
                proc = subprocess.run([str(BINARY), str(top), str(crd), '1e-5'],
                                      capture_output=True, text=True, env=env, timeout=90, check=True)
                energy, forces, virial, alpha, kmax = base.parse_probe(proc.stdout, proc.stderr)
                return {'energy': energy, 'forces': forces, 'virial': virial, 'alpha': alpha,
                        'kmax': kmax, 'topology_sha256': base.sha(top), 'coordinates_sha256': base.sha(crd)}

            for case_index, scee in enumerate(fixture['scee']):
                frames = []
                for index, frame in enumerate(fixture['frames_nm']):
                    xyz = np.asarray(frame)*10
                    output = evaluate(pairs.amber_topology(charges, scee), frame)
                    ref_e, ref_f = reference(xyz, BOX, charges, scee, 1e-10)
                    ref_e9, _ = reference(xyz, BOX, charges, scee, 1e-9)
                    convergence = [abs(ref_e-ref_e9)]
                    diagonal, step_errors = [], []
                    for axis in range(3):
                        derivatives = []
                        for h in (1e-4, 5e-5):
                            energies = []
                            for sign in (1, -1):
                                pos, box = base.strain(xyz, BOX, axis, sign*h)
                                if base.pair_membership(pos, box) != base.pair_membership(xyz, BOX):
                                    raise ValueError('pair crossed the real-space cutoff')
                                e10, _ = reference(pos, box, charges, scee, 1e-10)
                                e9, _ = reference(pos, box, charges, scee, 1e-9)
                                convergence.append(abs(e10-e9))
                                energies.append(e10)
                            derivatives.append(-(energies[0]-energies[1])/(2*h))
                        diagonal.append(derivatives[1])
                        step_errors.append(abs(derivatives[1]-derivatives[0]))
                    diagonal = np.asarray(diagonal)
                    gromacs = historic['result']['cases'][case_index]['frames'][index]['gromacs']
                    gforce = np.asarray(gromacs['forces_kj_mol_nm'])
                    if gforce.shape != (6, 3) or not np.isfinite(gforce).all() or not np.isfinite(ref_f).all():
                        raise ValueError('invalid reference forces')
                    error = np.abs(np.diag(output['virial'])-diagonal)
                    virial_check = {'passed': bool(np.all(error <= .01+1e-4*np.abs(diagonal))),
                                    'max_absolute_error': float(np.max(error)),
                                    'signed_delta': (np.diag(output['virial'])-diagonal).tolist()}
                    case = {'scee': scee, 'frame': index,
                        'topology_sha256': output['topology_sha256'], 'coordinates_sha256': output['coordinates_sha256'],
                        'alpha_per_angstrom': output['alpha'], 'kmax_diagnostic': output['kmax'],
                        'energy_kj_mol': output['energy'], 'forces_kj_mol_nm': output['forces'].tolist(),
                        'virial_kj_mol': output['virial'].tolist(),
                        'openmm_energy_kj_mol': ref_e, 'openmm_forces_kj_mol_nm': ref_f.tolist(),
                        'openmm_diagonal_virial_kj_mol': diagonal.tolist(),
                        'gromacs_energy_kj_mol': gromacs['potential_energy_kj_mol'],
                        'gromacs_forces_kj_mol_nm': gforce.tolist(),
                        'max_openmm_energy_convergence': max(convergence), 'strain_step_differences': step_errors,
                        'checks': {'openmm_converged': bool(max(convergence) < 1e-7),
                                   'strain_step_converged': bool(max(step_errors) < 1e-4),
                                   'openmm_forces': force_check(output['forces'], ref_f),
                                   'gromacs_forces': force_check(output['forces'], gforce),
                                   'diagonal_virial': virial_check}}
                    if frames:
                        origin = frames[0]
                        case['checks']['openmm_energy_change'] = energy_change(output['energy'], origin['energy_kj_mol'], ref_e, origin['openmm_energy_kj_mol'])
                        case['checks']['gromacs_energy_change'] = energy_change(output['energy'], origin['energy_kj_mol'], gromacs['potential_energy_kj_mol'], origin['gromacs_energy_kj_mol'])
                    frames.append(case)
                    report['cases'].append(case)
            reference_force = np.asarray(report['cases'][0]['openmm_forces_kj_mol_nm'])
            for name, scale, remove in (('wrong_scee', 1., False), ('missing_exclusion', 1.2, True)):
                output = evaluate(pairs.amber_topology(charges, scale, remove), fixture['frames_nm'][0])
                check = force_check(output['forces'], reference_force)
                report['negative_controls'].append({'name': name, 'topology_sha256': output['topology_sha256'],
                    'forces_kj_mol_nm': output['forces'].tolist(), 'comparison': check, 'detected': not check['passed']})
        if len(report['cases']) != 8 or len(report['negative_controls']) != 2:
            raise ValueError('missing cases or controls')
        if any(base.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('a pinned input changed')
        positive = all(all(v if isinstance(v, bool) else v['passed'] for v in c['checks'].values())
                       for c in report['cases'])
        controls = all(c['detected'] for c in report['negative_controls'])
        report['positive_passed'] = positive
        report['controls_detected'] = controls
        report['status'] = 'passed' if positive and controls else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
        'positive_passed': report.get('positive_passed'), 'controls_detected': report.get('controls_detected'),
        'cases': [{'scee': c['scee'], 'frame': c['frame'], 'checks': {
                  k: v if isinstance(v, bool) else v['passed'] for k, v in c['checks'].items()}}
                  for c in report['cases']],
        'controls': [{'name': c['name'], 'detected': c['detected']} for c in report['negative_controls']]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
