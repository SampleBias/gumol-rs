#!/usr/bin/env python3
"""Separate coupled OpenMM projections from an independent Decimal KKT solve."""
from decimal import Decimal, localcontext
import json
from pathlib import Path

import numpy as np
import openmm as mm

import decimal_water_fullstep_reference as decimal_base
import fullstep_pressure_reference as prior
import validate_coupled_constraint_pressure as coupled

GATE = coupled.GATE
PROTOCOL = GATE/'COUPLED_PROJECTION_FOLLOWUP_PROTOCOL.md'
REPORT = GATE/'coupled-projection-followup.json'
ORIGINAL = coupled.REPORT
MASSES = ((12., 1., 14., 16.), (1., 12., 14., 16.), (12., 12., 12., 12.))
D = Decimal


def decimal_jacobian(q, bonds):
    rows = [[D(0)]*(3*len(q)) for _ in bonds]
    for a, (i, j, _) in enumerate(bonds):
        for axis in range(3):
            delta = q[i][axis]-q[j][axis]
            rows[a][3*i+axis] = delta
            rows[a][3*j+axis] = -delta
    return rows


def decimal_position(trial, masses, bonds, precision):
    with localcontext() as ctx:
        ctx.prec = precision
        to_dec = decimal_base.dec
        m = [to_dec(x) for x in masses]
        bond = [(i, j, to_dec(length)) for i, j, length in bonds]
        initial = [to_dec(x) for row in trial for x in row]
        q = list(initial)
        multipliers = [D(0)]*len(bond)
        n, k = len(q), len(bond)
        for _ in range(30):
            qmat = [q[3*i:3*i+3] for i in range(len(m))]
            jac = decimal_jacobian(qmat, bond)
            residual = [m[i//3]*(q[i]-initial[i])+sum(jac[a][i]*multipliers[a] for a in range(k))
                        for i in range(n)]
            residual += [(sum((qmat[i][c]-qmat[j][c])**2 for c in range(3))-length**2)/2
                         for i, j, length in bond]
            if max(abs(x) for x in residual) < D(10)**(-(precision-12)):
                return +max(abs(x) for x in residual), [+x for x in q]
            matrix = [[D(0)]*(n+k) for _ in range(n+k)]
            for i in range(n):
                matrix[i][i] = m[i//3]
            for a, (i, j, _) in enumerate(bond):
                for axis in range(3):
                    x, y = 3*i+axis, 3*j+axis
                    matrix[x][x] += multipliers[a]
                    matrix[y][y] += multipliers[a]
                    matrix[x][y] -= multipliers[a]
                    matrix[y][x] -= multipliers[a]
                for i2 in range(n):
                    matrix[i2][n+a] = jac[a][i2]
                    matrix[n+a][i2] = jac[a][i2]
            update = decimal_base.solve(matrix, [-x for x in residual])
            q = [q[i]+update[i] for i in range(n)]
            multipliers = [multipliers[i]+update[n+i] for i in range(k)]
        raise ValueError('Decimal KKT position solve did not converge')


def decimal_velocity(q, trial, masses, bonds, precision):
    with localcontext() as ctx:
        ctx.prec = precision
        dec = decimal_base.dec
        qm = [[dec(v) for v in row] for row in q]
        vel = [dec(v) for row in trial for v in row]
        inverse = [D(1)/dec(m) for m in masses for _ in range(3)]
        jac = decimal_jacobian(qm, bonds)
        k, n = len(bonds), len(vel)
        gram = [[sum(jac[a][i]*inverse[i]*jac[b][i] for i in range(n)) for b in range(k)] for a in range(k)]
        rhs = [sum(jac[a][i]*vel[i] for i in range(n)) for a in range(k)]
        multiplier = decimal_base.solve(gram, rhs)
        return [+(vel[i]-inverse[i]*sum(jac[a][i]*multiplier[a] for a in range(k))) for i in range(n)]


def compare_decimal(low, high, binary):
    with localcontext() as ctx:
        ctx.prec = 90
        cross = max(abs(a-b) for a, b in zip(low, high))
        error = max(abs(a-decimal_base.dec(b)) for a, b in zip(high, np.asarray(binary).ravel()))
    return float(cross), float(error)


def geometry(q, bonds):
    return max(abs(float(np.linalg.norm(q[i]-q[j]))-length) for i, j, length in bonds)


def radial(q, v, bonds):
    return max(abs(float((q[i]-q[j])@(v[i]-v[j]))) for i, j, _ in bonds)


def openmm_result(operation, projector, q, trial, expected, masses, bonds):
    try:
        actual = projector.positions(trial) if operation == 'position' else projector.velocities(q, trial)
        finite = bool(np.isfinite(actual).all())
        bounded = finite and bool(np.max(np.abs(actual)) < 1e50)
        if not bounded:
            return {'finite': finite, 'bounded': False, 'passed': False}
        difference = float(np.max(np.abs(actual-expected)))
        net = float(np.max(np.abs(np.sum(masses[:, None]*(actual-trial), axis=0))))
        constraint_error = geometry(actual, bonds) if operation == 'position' else radial(q, actual, bonds)
        limit = 1e-9 if operation == 'position' else 1e-7
        return {'finite': True, 'bounded': True, 'max_difference': difference,
                'constraint_residual': constraint_error, 'net_projection_impulse_or_shift': net,
                'passed': bool(difference < limit and constraint_error < 1e-9 and net < 1e-9)}
    except Exception as exc:
        return {'finite': False, 'bounded': False, 'passed': False,
                'error': {'type': type(exc).__name__, 'message': str(exc)}}


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    failed = json.loads(ORIGINAL.read_text())
    if failed['status'] != 'failed' or failed['failure'] is None:
        raise ValueError('expected incomplete coupled-pressure failure')
    if failed['input_sha256'].get(str(Path(coupled.__file__).resolve())) != coupled.sha(Path(coupled.__file__).resolve()):
        raise ValueError('original validator source differs')
    paths = [ORIGINAL, PROTOCOL, Path(__file__).resolve(), Path(coupled.__file__).resolve(),
             Path(prior.__file__).resolve(), Path(decimal_base.__file__).resolve(),
             Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve()]
    pins = {str(p): coupled.sha(p) for p in paths}
    bonds = [(i, j, float(np.float32(np.linalg.norm(coupled.TEMPLATE[i]-coupled.TEMPLATE[j]))))
             for i, j in coupled.TOPOLOGIES['branch']]
    report = {'schema_version': 1, 'kind': 'coupled-projection-stage-followup',
              'status': 'incomplete', 'input_sha256': pins, 'openmm_version': mm.version.version,
              'numpy_version': np.__version__, 'bonds_nm': bonds, 'cases': [], 'failure': None,
              'limitations': 'Matched stages on one branched geometry; no full pressure or ensemble validation.'}
    try:
        for mass_values in MASSES:
            masses = np.asarray(mass_values)
            box, h = prior.CELLS[0], .001
            center = np.sum(masses[:, None]*coupled.TEMPLATE, axis=0)/masses.sum()
            initial = np.array([box[0]-.04, .31*box[1], .45*box[2]])+coupled.TEMPLATE-center
            whole = prior.whole_from_wrapped(np.mod(initial, box), box)
            dense = coupled.DenseProjector(masses, bonds)
            q0 = dense.positions(whole)
            v0 = dense.velocities(q0, coupled.RAW_V)
            first_trial = v0+.5*h*coupled.FORCE/masses[:, None]
            va = dense.velocities(q0, first_trial)
            drift = q0+h*va
            projected = dense.positions(drift)
            affine = projected*np.array([.9999, .9999, 1.0002])
            qplus = dense.positions(affine)
            half_velocity = va+(projected-drift)/h+(qplus-affine)/h
            final_trial = half_velocity+.5*h*coupled.FORCE/masses[:, None]
            final_velocity = dense.velocities(qplus, final_trial)
            projector = prior.OpenMMProjector(masses, bonds, h)
            stages = [('first_velocity', 'velocity', q0, first_trial, va),
                      ('drift_position', 'position', None, drift, projected),
                      ('postscale_position', 'position', None, affine, qplus),
                      ('final_velocity', 'velocity', qplus, final_trial, final_velocity)]
            case = {'masses_da': masses.tolist(), 'omitted_postscale_bond_error_nm': geometry(affine, bonds),
                    'stages': []}
            report['cases'].append(case)
            for name, operation, q, trial, expected in stages:
                if operation == 'position':
                    _, low = decimal_position(trial, masses, bonds, 60)
                    _, high = decimal_position(trial, masses, bonds, 80)
                    tolerance = 1e-10
                else:
                    low = decimal_velocity(q, trial, masses, bonds, 60)
                    high = decimal_velocity(q, trial, masses, bonds, 80)
                    tolerance = 1e-8
                precision_difference, binary_error = compare_decimal(low, high, expected)
                case['stages'].append({'name': name, 'operation': operation,
                    'decimal_precision_difference': precision_difference, 'binary64_error': binary_error,
                    'arithmetic_passed': bool(precision_difference < 1e-40 and binary_error < tolerance),
                    'openmm': openmm_result(operation, projector, q, trial, expected, masses, bonds)})
            case['negative_control_passed'] = bool(case['omitted_postscale_bond_error_nm'] > 1e-6)
            case['arithmetic_passed'] = case['negative_control_passed'] and all(s['arithmetic_passed'] for s in case['stages'])
        if len(report['cases']) != 3 or any(coupled.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('missing cases or changed inputs')
        report['status'] = 'passed' if all(c['arithmetic_passed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
        'cases': [{'masses_da': c['masses_da'], 'arithmetic_passed': c.get('arithmetic_passed'),
                   'omitted_postscale_bond_error_nm': c['omitted_postscale_bond_error_nm'],
                   'stages': c['stages']} for c in report['cases']]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
