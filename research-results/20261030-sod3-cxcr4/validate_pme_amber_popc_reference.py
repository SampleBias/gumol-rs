#!/usr/bin/env python3
"""Bounded static POPC comparison for the isolated Amber PME candidate."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import resource
import signal
import subprocess
import time

import numpy as np

import prepare_pme_amber_pairs_candidate as prepare
import validate_ewald_charge_virial as base

GATE = base.GATE
PROTOCOL = GATE/'PME_AMBER_POPC_REFERENCE_PROTOCOL.md'
REPORT = GATE/'pme-amber-popc-reference.json'
SPECIAL = GATE/'pme-amber-special-pairs.json'
PRIOR = GATE/'ewald-revised-heldout.json'
BINARY = Path('/tmp/gumol-phase2-pme-amber-order6-target/release/examples/phase2_pme_virial')
ARCHIVE = base.ROOT/'dev_archive/generated/ewald-revised-rule-20261108'
OUTPUT = base.ROOT/'dev_archive/generated/pme-amber-order6-popc-20261108'
SEEDS = (13061, 13079, 13093)
LIMIT = 2*1024**3
TIMEOUT = 90


def address_limit():
    resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))


def bounded(command, stdout_path, stderr_path, env):
    start = time.monotonic()
    with stdout_path.open('xb') as stdout, stderr_path.open('xb') as stderr:
        child = subprocess.Popen(command, stdout=stdout, stderr=stderr, env=env, preexec_fn=address_limit)
        timed_out = False
        while True:
            pid, status, usage = os.wait4(child.pid, os.WNOHANG)
            if pid:
                break
            if time.monotonic()-start >= TIMEOUT:
                timed_out = True
                os.kill(child.pid, signal.SIGKILL)
                _, status, usage = os.wait4(child.pid, 0)
                break
            time.sleep(.05)
        child.returncode = os.waitstatus_to_exitcode(status)
    return {'command': command, 'exit_code': child.returncode, 'timed_out': timed_out,
            'wall_seconds': time.monotonic()-start, 'peak_rss_kib': usage.ru_maxrss,
            'stdout_sha256': base.sha(stdout_path), 'stderr_sha256': base.sha(stderr_path)}


def parse_output(path):
    lines = path.read_text().splitlines()
    if len(lines) != 8277:
        raise ValueError('missing output or unexpected atom count')
    energy = lines[0].split()
    force = [line.split() for line in lines[1:8274]]
    virial = [line.split() for line in lines[8274:]]
    if (len(energy) != 2 or energy[0] != 'energy' or
            any(len(row) != 4 or row[0] != 'force' for row in force) or
            any(len(row) != 4 or row[0] != 'virial' for row in virial)):
        raise ValueError('invalid diagnostic output labels or shapes')
    energy = float(energy[1])
    forces = np.asarray([[float(x) for x in row[1:]] for row in force])
    virial = np.asarray([[float(x) for x in row[1:]] for row in virial])
    if not math.isfinite(energy) or not np.isfinite(forces).all() or not np.isfinite(virial).all():
        raise ValueError('nonfinite diagnostic output')
    return energy, forces


def force_check(actual, expected):
    if actual.shape != (8273, 3) or expected.shape != (8273, 3):
        raise ValueError('invalid force-array shape')
    if not np.isfinite(actual).all() or not np.isfinite(expected).all():
        raise ValueError('nonfinite force array')
    signed = actual-expected
    difference = np.abs(signed)
    limit = .01+1e-4*np.abs(expected)
    index = np.unravel_index(np.argmax(difference), difference.shape)
    return {'passed': bool(np.all(difference <= limit)),
            'components_over_limit': int(np.count_nonzero(difference > limit)),
            'max_absolute_error_kj_mol_nm': float(difference[index]),
            'max_error_atom_zero_based': int(index[0]), 'max_error_axis_zero_based': int(index[1]),
            'rms_error_kj_mol_nm': float(np.sqrt(np.mean(signed*signed)))}


def main():
    if REPORT.exists() or OUTPUT.exists():
        raise FileExistsError('report or raw output directory already exists')
    special, prior = json.loads(SPECIAL.read_text()), json.loads(PRIOR.read_text())
    if special['status'] != 'passed' or prior['status'] != 'passed':
        raise ValueError('prerequisite comparison did not pass')
    source_paths = [BINARY, prepare.DEST/prepare.REL,
                    prepare.DEST/'gumol-core/src/energy/global/ewald.rs',
                    prepare.DEST/'gumol-core/src/energy/global/pme.rs', prepare.DEST/prepare.EXAMPLE]
    if any(base.sha(p) != special['input_sha256'][str(p)] for p in source_paths):
        raise ValueError('candidate binary or source changed since special-pair comparison')
    inputs = source_paths+[SPECIAL, PRIOR, PROTOCOL, Path(__file__).resolve()]
    for seed in SEEDS:
        fixture = ARCHIVE/f'gumol-ewald-unseen-states-20261108/{seed}'
        refs = ARCHIVE/f'gumol-ewald-revised-heldout-20261108/{seed}'
        case = next(c for c in prior['cases'] if c['seed'] == seed)
        for name in ('popc-smoke.prmtop', 'popc-smoke.inpcrd'):
            path = fixture/name
            original = f'/tmp/gumol-ewald-unseen-states-20261108/{seed}/{name}'
            if base.sha(path) != prior['input_sha256'][original]:
                raise ValueError('input fixture identity differs')
            inputs.append(path)
        for tolerance in ('1e-09', '1e-10'):
            path = refs/f'reference-{tolerance}.txt'
            if base.sha(path) != case['references'][tolerance]['forces_sha256']:
                raise ValueError('reference force-array identity differs')
            inputs.append(path)
    pins = {str(p): base.sha(p) for p in inputs}
    OUTPUT.mkdir(parents=True)
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    report = {'schema_version': 1, 'kind': 'experimental-amber-pme-related-popc',
              'status': 'incomplete', 'input_sha256': pins, 'cases': [], 'failure': None,
              'limits': {'wall_seconds': TIMEOUT, 'address_space_bytes': LIMIT},
              'raw_output_directory': str(OUTPUT),
              'limitations': 'Three related reused cropped static states; shared Amber inputs, no membrane or production validation.'}
    try:
        for seed in SEEDS:
            previous = next(c for c in prior['cases'] if c['seed'] == seed)
            fixture = ARCHIVE/f'gumol-ewald-unseen-states-20261108/{seed}'
            refs = ARCHIVE/f'gumol-ewald-revised-heldout-20261108/{seed}'
            ref = np.loadtxt(refs/'reference-1e-10.txt')
            ref9 = np.loadtxt(refs/'reference-1e-09.txt')
            e_ref = previous['references']['1e-10']['energy']
            e_ref9 = previous['references']['1e-09']['energy']
            convergence = {'energy_error_kj_mol': abs(e_ref9-e_ref),
                           'energy_limit_kj_mol': .01+1e-5*abs(e_ref),
                           'forces': force_check(ref9, ref)}
            convergence['passed'] = (math.isfinite(e_ref) and math.isfinite(e_ref9) and
                                     convergence['energy_error_kj_mol'] <= convergence['energy_limit_kj_mol'] and
                                     convergence['forces']['passed'])
            stdout, stderr = OUTPUT/f'{seed}.stdout', OUTPUT/f'{seed}.stderr'
            command = [str(BINARY), str(fixture/'popc-smoke.prmtop'), str(fixture/'popc-smoke.inpcrd'), '1e-5']
            run = bounded(command, stdout, stderr, env)
            case = {'seed': seed, 'run': run, 'reference_convergence': convergence}
            report['cases'].append(case)
            if run['exit_code'] != 0 or run['timed_out']:
                raise ValueError(f'diagnostic failed for seed {seed}')
            energy, forces = parse_output(stdout)
            match = re.search(r'alpha_per_angstrom ([0-9.eE+-]+) kmax (\d+)\b', stderr.read_text())
            if match is None:
                raise ValueError('missing Ewald parameters')
            energy_error = abs(energy-e_ref)
            energy_limit = .01+1e-5*abs(e_ref)
            case.update({'alpha_per_angstrom': float(match.group(1)), 'kmax_diagnostic': int(match.group(2)),
                         'energy_kj_mol': energy, 'reference_energy_kj_mol': e_ref,
                         'energy_error_kj_mol': energy_error, 'energy_limit_kj_mol': energy_limit,
                         'energy_passed': bool(energy_error <= energy_limit),
                         'forces': force_check(forces, ref)})
            case['passed'] = convergence['passed'] and case['energy_passed'] and case['forces']['passed']
        if len(report['cases']) != 3 or any(base.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('missing cases or changed inputs')
        report['status'] = 'passed' if all(c['passed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
        'cases': [{k: c.get(k) for k in ('seed', 'passed', 'energy_error_kj_mol',
                   'energy_limit_kj_mol', 'forces', 'run')} for c in report['cases']]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
