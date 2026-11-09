#!/usr/bin/env python3
"""Compare coupled hydrogen-branch projection in a shared research sequence."""
import json
import math
from pathlib import Path

import numpy as np
import openmm as mm

import diagnose_coupled_projection as stages
import fullstep_pressure_reference as prior
import validate_coupled_constraint_pressure as coupled

GATE = coupled.GATE
PROTOCOL = GATE / 'HYDROGEN_BRANCH_LONG_PROTOCOL.md'
REPORT = GATE / 'hydrogen-branch-long.json'
MASSES = np.array([1., 12., 1., 1.])
LENGTH = .109
TEMPLATE = np.array([[LENGTH, 0., 0.], [0., 0., 0.],
                     [-LENGTH/3, LENGTH*math.sqrt(8.)/3, 0.],
                     [-LENGTH/3, -LENGTH*math.sqrt(2.)/3, LENGTH*math.sqrt(6.)/3]])
PAIRS = ((0, 1), (1, 2), (1, 3))
LIMITS = {'position_nm': 1e-6, 'velocity_nm_ps': 1e-4, 'box_nm': 1e-6,
          'impulse_da_nm_ps': 1e-5, 'pressure_bar': .005,
          'bond_error_nm': 1e-9, 'radial_velocity_nm2_ps': 1e-9,
          'max_net_impulse_dalton_nm_ps': 1e-9, 'momentum_balance_dalton_nm_ps': 1e-9}


def run_case(cell_index, timestep_fs, kappa):
    h = timestep_fs / 1000.
    box = prior.CELLS[cell_index].copy()
    bonds = [(i, j, float(np.float32(np.linalg.norm(TEMPLATE[i]-TEMPLATE[j])))) for i, j in PAIRS]
    dense = coupled.DenseProjector(MASSES, bonds)
    reference = prior.OpenMMProjector(MASSES, bonds, h)
    center = np.sum(MASSES[:, None]*TEMPLATE, axis=0)/MASSES.sum()
    initial = np.array([box[0]-.04, .31*box[1], .45*box[2]])+TEMPLATE-center
    whole = prior.whole_from_wrapped(np.mod(initial, box), box)
    q = dense.positions(whole)
    v = dense.velocities(q, coupled.RAW_V)
    dense_state = {'q': q, 'v': v, 'box': box, 'previous_pressure': None}
    ref_state = {'q': q.copy(), 'v': v.copy(), 'box': box.copy(), 'previous_pressure': None}
    case = {'cell_index': cell_index, 'timestep_fs': timestep_fs,
            'compressibility_per_bar': kappa, 'crosses_boundary': bool(np.any(initial < 0) or np.any(initial >= box)),
            'steps_completed': 0, 'maximum': {key: 0. for key in LIMITS},
            'first_failed_step': {}, 'checkpoints': [], 'max_omitted_postscale_bond_error_nm': 0.,
            'failure': None}
    try:
        for step in range(1, 2001):
            old_dense, old_ref = dense_state, ref_state
            dense_state = prior.full_step(old_dense, MASSES, bonds, TEMPLATE, coupled.FORCE, h, kappa, dense)
            ref_state = prior.full_step(old_ref, MASSES, bonds, TEMPLATE, coupled.FORCE, h, kappa, reference)
            error = coupled.step_errors(dense_state, ref_state)
            dense_residual = prior.residuals(dense_state, MASSES, bonds, coupled.FORCE, old_dense['v'], h)
            ref_residual = prior.residuals(ref_state, MASSES, bonds, coupled.FORCE, old_ref['v'], h)
            metrics = {key: error[key] for key in ('position_nm', 'velocity_nm_ps', 'box_nm',
                                                    'impulse_da_nm_ps', 'pressure_bar')}
            metrics.update({key: max(dense_residual[key], ref_residual[key]) for key in LIMITS if key not in metrics})
            for key, value in metrics.items():
                if not math.isfinite(value):
                    raise ValueError(f'nonfinite {key}')
                case['maximum'][key] = max(case['maximum'][key], value)
                if value >= LIMITS[key] and key not in case['first_failed_step']:
                    case['first_failed_step'][key] = step
            omitted = stages.geometry(dense_state['q_affine'], bonds)
            case['max_omitted_postscale_bond_error_nm'] = max(case['max_omitted_postscale_bond_error_nm'], omitted)
            case['steps_completed'] = step
            if step == 1 or step % 100 == 0:
                case['checkpoints'].append({'step': step, 'metrics': metrics,
                                            'dense_box_nm': dense_state['box'].tolist(),
                                            'scale': dense_state['scale'].tolist()})
        change = float(np.max(np.abs(dense_state['box']-box)))
        case['cell_change_nm'] = change
        case['scale_passed'] = bool(change < 1e-12 if kappa == 0 else change > 1e-8)
        case['omitted_projection_control_passed'] = (None if kappa == 0 else
            bool(case['max_omitted_postscale_bond_error_nm'] > 1e-10))
        case['passed'] = bool(case['crosses_boundary'] and not case['first_failed_step'] and case['scale_passed']
                              and (kappa == 0 or case['omitted_projection_control_passed']))
    except Exception as exc:
        case['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
        case['passed'] = False
    return case


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    files = [PROTOCOL, Path(__file__).resolve(), Path(coupled.__file__).resolve(),
             Path(prior.__file__).resolve(), Path(stages.__file__).resolve(),
             Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve()]
    pins = {str(p): coupled.sha(p) for p in files}
    report = {'schema_version': 1, 'kind': 'hydrogen-branch-shared-sequence', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version, 'numpy_version': np.__version__,
              'masses_da': MASSES.tolist(), 'template_nm': TEMPLATE.tolist(), 'limits': LIMITS,
              'cases': [], 'failure': None,
              'limitations': 'Synthetic constant-force shared pressure convention; no actual Gumol trajectory, force field, thermostat or ensemble validation.'}
    try:
        for cell in range(2):
            for timestep in (1., 2.):
                for kappa in (0., 4.5e-5):
                    case = run_case(cell, timestep, kappa)
                    report['cases'].append(case)
                    print(json.dumps({'cell': cell, 'timestep_fs': timestep, 'kappa': kappa,
                                      'steps': case['steps_completed'], 'passed': case['passed'],
                                      'failure': case['failure']}), flush=True)
        if any(coupled.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input changed during comparison')
        report['status'] = 'passed' if len(report['cases']) == 8 and all(c['passed'] for c in report['cases']) else 'failed'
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
