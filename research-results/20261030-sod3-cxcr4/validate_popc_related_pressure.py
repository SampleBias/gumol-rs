#!/usr/bin/env python3
"""Test molecular pressure on two related cropped POPC states."""
import argparse
import json
import os
from pathlib import Path
import sys
import tempfile

import openmm as mm

import audit_popc_molecular_strain as audit
import validate_ewald_charge_virial as base
import validate_pme_amber_popc_reference as bounded
import validate_popc_molecular_pressure as reference
import validate_popc_postconstraint_reference as previous

ROOT, GATE = base.ROOT, base.GATE
PROTOCOL = GATE/'POPC_RELATED_PRESSURE_FOLLOWUP_PROTOCOL.md'
REPORT = GATE/'popc-related-pressure-followup.json'
SEEDS = (13079, 13093)
STRAINS = (1e-8, 5e-9)


def worker(kind, top, state, axis):
    reference.STRAINS = STRAINS
    if kind == 'cutoff':
        _, amber, _, _, box, _, whole, centers, _ = reference.load_state(top, state)
        return reference.single_sided_audit(amber, whole, centers, box)
    return reference.reference_axis(top, state, axis)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker', choices=('cutoff', 'axis'))
    parser.add_argument('--top', type=Path)
    parser.add_argument('--state', type=Path)
    parser.add_argument('--axis', type=int)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(worker(args.worker, args.top, args.state, args.axis), allow_nan=False))
        return
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    first = json.loads(reference.REPORT.read_text())
    audit_report = json.loads(reference.STRAIN_REPORT.read_text())
    old = json.loads(previous.REPORT.read_text())
    if first['status'] != 'passed' or audit_report['status'] != 'completed' or old['status'] != 'passed':
        raise ValueError('required reference or audit did not pass')
    for seed in SEEDS:
        case = next(case for case in audit_report['cases'] if case['seed'] == seed)
        if any(row['ordinary_active_pairs'] for row in case['audit']['counts'] if row['strain'] == 1e-8):
            raise ValueError(f'prior endpoint condition differs for seed {seed}')
    paths = [PROTOCOL, reference.REPORT, reference.STRAIN_REPORT, previous.REPORT,
             Path(__file__).resolve(), Path(reference.__file__).resolve(), Path(audit.__file__).resolve(),
             Path(previous.__file__).resolve(), Path(bounded.__file__).resolve(),
             Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve(), reference.EXAMPLE,
             reference.BINARY, ROOT/'Cargo.lock']
    for path in (reference.EXAMPLE, reference.BINARY):
        if first['input_sha256'].get(str(path)) != base.sha(path):
            raise ValueError(f'first reference input differs: {path}')
    for seed in SEEDS:
        for name in ('popc-smoke.prmtop', 'popc-smoke.inpcrd'):
            path = previous.ARCHIVE/str(seed)/name
            if old['input_sha256'].get(str(path)) != base.sha(path):
                raise ValueError(f'fixture identity differs: {path}')
            paths.append(path)
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        for path in sorted((ROOT/crate/'src').rglob('*.rs')):
            if first['input_sha256'].get(str(path)) != base.sha(path):
                raise ValueError(f'first reference source differs: {path}')
            paths.append(path)
    pins = {str(path): base.sha(path) for path in paths}
    report = {'schema_version': 1, 'kind': 'popc-related-pressure-followup', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version,
              'strains': STRAINS, 'limits': {'wall_seconds_per_calculation': 120, 'address_space_bytes': 2*1024**3},
              'cases': [], 'failure': None,
              'limitations': 'Two related cropped static states, shared topology, no membrane/GPU/ensemble validation.'}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    bounded.TIMEOUT = 120
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-popc-related-pressure-') as name:
            directory = Path(name)
            for seed in SEEDS:
                case = {'seed': seed, 'axes': [], 'failure': None}
                report['cases'].append(case)
                try:
                    top = previous.ARCHIVE/str(seed)/'popc-smoke.prmtop'
                    crd = previous.ARCHIVE/str(seed)/'popc-smoke.inpcrd'
                    state, err = directory/f'{seed}-state.json', directory/f'{seed}-state.err'
                    run = bounded.bounded([str(reference.BINARY), str(top), str(crd)], state, err, env)
                    case['gumol_run'] = run
                    case['gumol_stderr'] = err.read_text(errors='replace')[-4000:]
                    if run['exit_code'] != 0 or run['timed_out']:
                        raise ValueError('Gumol calculation failed or timed out')
                    data = json.loads(state.read_text())
                    case['gumol_pressure_bar'] = data['pressure_bar']
                    output, err = directory/f'{seed}-cutoff.json', directory/f'{seed}-cutoff.err'
                    cmd = [sys.executable, str(Path(__file__).resolve()), '--worker', 'cutoff', '--top', str(top), '--state', str(state)]
                    cutoff_run = bounded.bounded(cmd, output, err, env)
                    case['cutoff_run'] = cutoff_run
                    if cutoff_run['exit_code'] != 0 or cutoff_run['timed_out']:
                        raise ValueError(f'cutoff audit failed: {err.read_text(errors="replace")[-2000:]}')
                    case['cutoff_audit'] = json.loads(output.read_text())
                    if not case['cutoff_audit']['passed']:
                        raise ValueError('active pair crosses cutoff relative to unstrained state')
                    print(json.dumps({'seed': seed, 'cutoff_audit_passed': True}), flush=True)
                    for axis in range(3):
                        output, err = directory/f'{seed}-axis{axis}.json', directory/f'{seed}-axis{axis}.err'
                        cmd = [sys.executable, str(Path(__file__).resolve()), '--worker', 'axis', '--axis', str(axis), '--top', str(top), '--state', str(state)]
                        axis_run = bounded.bounded(cmd, output, err, env)
                        result = {'axis': axis, 'run': axis_run}
                        case['axes'].append(result)
                        if axis_run['exit_code'] != 0 or axis_run['timed_out']:
                            raise ValueError(f'axis {axis} reference failed: {err.read_text(errors="replace")[-2000:]}')
                        reference_axis = json.loads(output.read_text())
                        coarse, fine = [item['pressure_bar'] for item in reference_axis['estimates']]
                        conv_error, conv_limit = abs(coarse-fine), .05+5e-5*abs(fine)
                        error, limit = abs(data['pressure_bar'][axis]-fine), .1+1e-4*abs(fine)
                        result.update(result=reference_axis, convergence_error_bar=conv_error,
                                      convergence_limit_bar=conv_limit, pressure_error_bar=error,
                                      pressure_limit_bar=limit,
                                      passed=bool(conv_error <= conv_limit and error <= limit))
                        print(json.dumps({'seed': seed, 'axis': axis, 'passed': result['passed'],
                                          'error_bar': error, 'convergence_error_bar': conv_error}), flush=True)
                    case['passed'] = len(case['axes']) == 3 and all(axis['passed'] for axis in case['axes'])
                except Exception as exc:
                    case['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
                    case['passed'] = False
                    print(json.dumps({'seed': seed, 'failure': case['failure']}), flush=True)
        if any(base.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input changed during comparison')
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
