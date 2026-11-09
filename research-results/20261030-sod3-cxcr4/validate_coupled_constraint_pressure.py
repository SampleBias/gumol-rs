#!/usr/bin/env python3
"""Compare general coupled-constraint projections at matched pressure stages."""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import openmm as mm

import fullstep_pressure_reference as prior

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
PROTOCOL = GATE/'COUPLED_CONSTRAINT_PRESSURE_PROTOCOL.md'
REPORT = GATE/'coupled-constraint-pressure.json'
MASSES = np.array([12., 1., 14., 16.])
FORCE = np.array([[6., -8., 3.], [-9., 2., 1.], [4., 5., -7.], [-1., 1., 3.]])
RAW_V = np.array([[.07, -.11, .03], [.19, .04, -.08], [-.15, .06, .11], [.04, -.08, -.02]])
TEMPLATE = np.array([[0., 0., 0.], [.1, 0., 0.], [.13, .1, 0.], [.2, .12, .07]])
TOPOLOGIES = {'chain': ((0, 1), (1, 2), (2, 3)), 'branch': ((0, 1), (1, 2), (1, 3))}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def position_project(trial, masses, bonds):
    """Solve the mass-metric constrained minimum with Newton's KKT equations."""
    n, constraints = len(masses), len(bonds)
    trial_flat = trial.ravel()
    q = trial_flat.copy()
    multipliers = np.zeros(constraints)
    for iteration in range(30):
        qmat = q.reshape(n, 3)
        jac = prior.jacobian(qmat, bonds)
        residual = np.r_[np.repeat(masses, 3)*(q-trial_flat)+jac.T@multipliers,
                         [((qmat[i]-qmat[j])@(qmat[i]-qmat[j])-length**2)/2
                          for i, j, length in bonds]]
        if not np.isfinite(residual).all():
            raise ValueError('nonfinite KKT residual')
        if np.max(np.abs(residual)) < 1e-13:
            return qmat, float(np.max(np.abs(residual))), iteration
        matrix = np.zeros((3*n+constraints, 3*n+constraints))
        matrix[:3*n, :3*n] = np.diag(np.repeat(masses, 3))
        for k, (i, j, _) in enumerate(bonds):
            for axis in range(3):
                a, b = 3*i+axis, 3*j+axis
                matrix[a, a] += multipliers[k]
                matrix[b, b] += multipliers[k]
                matrix[a, b] -= multipliers[k]
                matrix[b, a] -= multipliers[k]
        matrix[:3*n, 3*n:] = jac.T
        matrix[3*n:, :3*n] = jac
        update = np.linalg.solve(matrix, -residual)
        q += update[:3*n]
        multipliers += update[3*n:]
    raise ValueError('position KKT did not converge')


class DenseProjector:
    def __init__(self, masses, bonds):
        self.masses = masses
        self.bonds = bonds
        self.max_residual = 0.

    def positions(self, trial):
        q, residual, _ = position_project(trial, self.masses, self.bonds)
        self.max_residual = max(self.max_residual, residual)
        return q

    def velocities(self, q, trial):
        return prior.project_velocity(q, trial, self.masses, self.bonds)


def compare(a, b):
    return float(np.max(np.abs(np.asarray(a)-np.asarray(b))))


def step_errors(actual, reference):
    return {'position_nm': compare(actual['q'], reference['q']),
            'velocity_nm_ps': compare(actual['v'], reference['v']),
            'box_nm': compare(actual['box'], reference['box']),
            'impulse_da_nm_ps': max(compare(actual['impulses'][k], reference['impulses'][k]) for k in ('A', 'D', 'S', 'B')),
            'moment_kj_mol': max(compare(actual['moments'][k], reference['moments'][k]) for k in ('A', 'D', 'S', 'B')),
            'combined_moment_kj_mol': compare(sum(actual['moments'].values()), sum(reference['moments'].values())),
            'pressure_bar': compare(actual['pressure'], reference['pressure'])}


def residual(state, previous_v, bonds, h):
    return prior.residuals(state, MASSES, bonds, FORCE, previous_v, h)


def axis_swap_state(state):
    swap = np.array([1, 0, 2])
    pressure = state['previous_pressure']
    return {'q': state['q'][:, swap], 'v': state['v'][:, swap], 'box': state['box'][swap],
            'previous_pressure': None if pressure is None else pressure[np.ix_(swap, swap)]}


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    paths = [Path(__file__).resolve(), Path(prior.__file__).resolve(), PROTOCOL,
             GATE/'POSTSCALE_IMPULSE_CONVENTION_V1.md', Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve()]
    pins = {str(p): sha(p) for p in paths}
    report = {'schema_version': 1, 'kind': 'coupled-constraint-fullstep-research',
              'status': 'incomplete', 'input_sha256': pins, 'openmm_version': mm.version.version,
              'numpy_version': np.__version__, 'masses_da': MASSES.tolist(),
              'forces_kj_mol_nm': FORCE.tolist(), 'raw_velocities_nm_ps': RAW_V.tolist(),
              'template_nm': TEMPLATE.tolist(), 'cases': [], 'failure': None,
              'limitations': 'Shared pressure convention, thermostat-free synthetic constant-force fixtures, not a Gumol trajectory or ensemble validation.'}
    try:
        for name, pairs in TOPOLOGIES.items():
            bonds = [(i, j, float(np.float32(np.linalg.norm(TEMPLATE[i]-TEMPLATE[j])))) for i, j in pairs]
            for cell_index, box in enumerate(prior.CELLS):
                for h in (.001, .002):
                    for kappa in (0., .003):
                        dense = DenseProjector(MASSES, bonds)
                        center = np.sum(MASSES[:, None]*TEMPLATE, axis=0)/MASSES.sum()
                        initial = np.array([box[0]-.04, .31*box[1], .45*box[2]])+TEMPLATE-center
                        whole = prior.whole_from_wrapped(np.mod(initial, box), box)
                        q0 = dense.positions(whole)
                        v0 = dense.velocities(q0, RAW_V)
                        seed = {'q': q0, 'v': v0, 'box': box.copy(), 'previous_pressure': None}
                        swap_seed = axis_swap_state(seed)
                        a, b, swapped = seed, seed, swap_seed
                        projector = prior.OpenMMProjector(MASSES, bonds, h)
                        swapped_projector = DenseProjector(MASSES, bonds)
                        case = {'topology': name, 'bonds_nm': bonds, 'cell_index': cell_index,
                                'timestep_fs': h*1000, 'compressibility_per_bar': kappa,
                                'crosses_initial_boundary': bool(np.any(initial < 0) or np.any(initial >= box)),
                                'steps': []}
                        report['cases'].append(case)
                        for step in range(20):
                            old_a, old_b = a, b
                            a = prior.full_step(old_a, MASSES, bonds, TEMPLATE, FORCE, h, kappa, dense)
                            b = prior.full_step(old_b, MASSES, bonds, TEMPLATE, FORCE, h, kappa, projector)
                            swapped = prior.full_step(swapped, MASSES, bonds, TEMPLATE[:, [1, 0, 2]],
                                                      FORCE[:, [1, 0, 2]], h, kappa, swapped_projector)
                            errors = step_errors(a, b)
                            ar, br = residual(a, old_a['v'], bonds, h), residual(b, old_b['v'], bonds, h)
                            checks = {'position': errors['position_nm'] < 1e-9,
                                      'velocity': errors['velocity_nm_ps'] < 1e-7,
                                      'box': errors['box_nm'] < 1e-9,
                                      'impulse': errors['impulse_da_nm_ps'] < 1e-6,
                                      'pressure': errors['pressure_bar'] < 1e-4,
                                      'bond': max(ar['bond_error_nm'], br['bond_error_nm']) < 1e-9,
                                      'radial': max(ar['radial_velocity_nm2_ps'], br['radial_velocity_nm2_ps']) < 1e-9,
                                      'net_impulse': max(ar['max_net_impulse_dalton_nm_ps'], br['max_net_impulse_dalton_nm_ps']) < 1e-9,
                                      'momentum_balance': max(ar['momentum_balance_dalton_nm_ps'], br['momentum_balance_dalton_nm_ps']) < 1e-9}
                            case['steps'].append({'step': step+1, 'errors': errors, 'dense_residuals': ar,
                                                  'openmm_residuals': br, 'checks': checks,
                                                  'scale': a['scale'].tolist()})
                        swap = [1, 0, 2]
                        axis_errors = {'position_nm': compare(a['q'][:, swap], swapped['q']),
                                       'velocity_nm_ps': compare(a['v'][:, swap], swapped['v']),
                                       'pressure_bar': compare(a['pressure'][np.ix_(swap, swap)], swapped['pressure'])}
                        case['axis_swap_errors'] = axis_errors
                        case['axis_swap_passed'] = (axis_errors['position_nm'] < 1e-9 and
                            axis_errors['velocity_nm_ps'] < 1e-7 and axis_errors['pressure_bar'] < 1e-4)
                        change = float(np.max(np.abs(a['box']-box)))
                        case['cell_change_nm'] = change
                        case['scale_passed'] = bool(change < 1e-12 if kappa == 0 else change > 1e-12)
                        case['max_kkt_residual'] = dense.max_residual
                        case['passed'] = bool(case['crosses_initial_boundary'] and case['axis_swap_passed'] and
                            case['scale_passed'] and all(all(s['checks'].values()) for s in case['steps']))
        if len(report['cases']) != 16 or any(sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('missing cases or changed inputs')
        report['status'] = 'passed' if all(c['passed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
                      'cases': len(report['cases']),
                      'failed_cases': [(c['topology'], c['cell_index'], c['timestep_fs'], c['compressibility_per_bar'])
                                       for c in report['cases'] if not c.get('passed')]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
