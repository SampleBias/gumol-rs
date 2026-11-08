#!/usr/bin/env python3
"""Compare alpha and reciprocal cutoff on one previously used POPC state."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import time

import numpy as np
from validate_ewald_axis_permutations import within

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
ALPHAS = (0.33930702122075557, 0.40147348170157293)
KMAX = (32, 48)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def delta(a, b):
    d = a-b
    return {'max_abs': float(np.max(np.abs(d))), 'rms': float(np.sqrt(np.mean(d*d)))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('binary', 'fixture', 'prior-control', 'prior-dir', 'convergence',
                 'reference-dir', 'work-dir', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    args = parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new paths')
    control = json.loads(args.prior_control.read_text())
    convergence = json.loads(args.convergence.read_text())['result']
    top, crd = args.fixture/'popc-smoke.prmtop', args.fixture/'popc-smoke.inpcrd'
    for path in (top, crd):
        if sha(path) != control['input_sha256'][str(path)]:
            raise ValueError('fixture identity mismatch')
    refpath = args.reference_dir/'Reference-1e-10-forces.txt'
    oldpath = args.prior_dir/'candidate-1e-05.txt'
    if sha(refpath) != convergence['reference']['forces_sha256'] or sha(oldpath) != control['cases'][0]['stdout_sha256']:
        raise ValueError('prior snapshot identity mismatch')
    paths = [args.binary, top, crd, args.prior_control, args.convergence, refpath, oldpath,
             Path(__file__).resolve(), ROOT/'research-results/20261030-sod3-cxcr4/validate_ewald_axis_permutations.py',
             GATE/'EWALD_SPLIT_DIAGNOSTIC_PROTOCOL.md', GATE/'ewald-split-diagnostic.patch']
    pins = {str(p): sha(p) for p in paths}
    reference = np.loadtxt(refpath)
    with oldpath.open() as f:
        tag, value = f.readline().split()
        old_energy, old_forces = float(value), np.loadtxt(f)
    if tag != 'energy_kj_mol' or old_forces.shape != reference.shape:
        raise ValueError('prior snapshot malformed')
    args.work_dir.mkdir(parents=True)
    cases = []
    arrays = {}
    for index, alpha in enumerate(ALPHAS):
        for k in KMAX:
            key = f'alpha{index}-k{k}'
            env = dict(os.environ, RAYON_NUM_THREADS='4', OMP_NUM_THREADS='1',
                       GUMOL_DIAGNOSTIC_EWALD_ALPHA=str(alpha), GUMOL_DIAGNOSTIC_EWALD_KMAX=str(k))
            start = time.monotonic()
            try:
                proc = subprocess.run([str(args.binary.resolve()), str(top.resolve()), str(crd.resolve()), '1e-5'],
                                      capture_output=True, text=True, env=env, timeout=180)
                (args.work_dir/(key+'.txt')).write_text(proc.stdout)
                (args.work_dir/(key+'.stderr')).write_text(proc.stderr)
                case = {'key': key, 'alpha': alpha, 'kmax': k, 'seconds': time.monotonic()-start,
                        'exit_code': proc.returncode, 'stdout_sha256': sha(args.work_dir/(key+'.txt')),
                        'stderr_sha256': sha(args.work_dir/(key+'.stderr'))}
                if proc.returncode:
                    case['failure'] = proc.stderr[-2000:]
                else:
                    with (args.work_dir/(key+'.txt')).open() as f:
                        tag, value = f.readline().split()
                        energy, forces = float(value), np.loadtxt(f)
                    if tag != 'energy_kj_mol' or forces.shape != reference.shape or not np.all(np.isfinite(forces)):
                        raise ValueError('invalid output')
                    arrays[key] = (energy, forces)
                    diff = forces-reference
                    diffpath = args.work_dir/(key+'-signed-reference-delta.txt')
                    np.savetxt(diffpath, diff, fmt='%.17g')
                    comparison = within(energy, forces, convergence['reference']['energy'], reference)
                    comparison['force_components_over_limit'] = int(np.count_nonzero(
                        np.abs(diff) > 0.01+1e-4*np.abs(reference)))
                    case.update({'parameters': proc.stderr.splitlines()[0], 'comparison': comparison,
                                 'signed_reference_delta_sha256': sha(diffpath)})
            except subprocess.TimeoutExpired:
                case = {'key': key, 'alpha': alpha, 'kmax': k, 'failure': 'timeout after 180 seconds'}
            cases.append(case)
    measures = {}
    for name, a, b in [('reciprocal_low_alpha', 'alpha0-k48', 'alpha0-k32'),
                       ('reciprocal_high_alpha', 'alpha1-k48', 'alpha1-k32'),
                       ('alpha_at_k32', 'alpha1-k32', 'alpha0-k32'),
                       ('alpha_at_k48', 'alpha1-k48', 'alpha0-k48')]:
        if a in arrays and b in arrays:
            ea, fa = arrays[a]; eb, fb = arrays[b]
            path = args.work_dir/(name+'-signed-delta.txt')
            np.savetxt(path, fa-fb, fmt='%.17g')
            measures[name] = {'energy_delta_kj_mol': ea-eb, 'force_delta_kj_mol_nm': delta(fa, fb),
                              'signed_delta_sha256': sha(path)}
    reproduction = None
    if 'alpha0-k32' in arrays:
        en, force = arrays['alpha0-k32']
        reproduction = {'energy_abs': abs(en-old_energy), 'force': delta(force, old_forces)}
        reproduction['passed'] = reproduction['energy_abs'] < 1e-8 and reproduction['force']['max_abs'] < 1e-7
    if any(sha(Path(path)) != value for path, value in pins.items()):
        raise ValueError('inputs changed')
    report = {'schema_version': 1, 'kind': 'posthoc-popc-ewald-split-diagnostic',
              'status': 'completed' if len(arrays) == 4 and reproduction and reproduction['passed'] else 'failed',
              'input_sha256': pins, 'cases': cases, 'differences': measures, 'prior_reproduction': reproduction,
              'max_child_rss_kib': resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
              'limitations': 'Single previously used static state; fixed-k alpha differences mix effects; no dynamics validation.'}
    with args.output.open('x') as f:
        json.dump(report, f, indent=2, allow_nan=False); f.write('\n')
    print(json.dumps(report, indent=2))
    if report['status'] != 'completed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
