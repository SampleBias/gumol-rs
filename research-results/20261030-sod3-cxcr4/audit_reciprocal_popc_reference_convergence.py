#!/usr/bin/env python3
"""Post-hoc convergence of the fixed-state OpenMM Reference calculation."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

from validate_ewald_axis_permutations import within

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
WORKER = ROOT / 'research-results/20261030-sod3-cxcr4/audit_reciprocal_popc_reference_precision.py'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('fixture', 'control', 'control-dir', 'precision', 'precision-dir', 'work-dir', 'output'):
        parser.add_argument('--' + name, required=True, type=Path)
    args = parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new paths')
    control = json.loads(args.control.read_text())
    precision = json.loads(args.precision.read_text())
    previous = next(x for x in precision['results'] if x['platform'] == 'Reference')
    old_file = args.precision_dir / 'Reference-forces.txt'
    if sha(old_file) != previous['reference']['forces_sha256']:
        raise ValueError('old Reference forces differ')
    for name in ('popc-smoke.prmtop', 'popc-smoke.inpcrd'):
        path = args.fixture / name
        if control['input_sha256'].get(str(path)) != sha(path):
            raise ValueError('fixture differs')
    candidates = []
    for case in control['cases']:
        path = args.control_dir / ('candidate-' + str(case['accuracy']) + '.txt')
        if sha(path) != case['stdout_sha256']:
            raise ValueError('candidate differs')
        with path.open() as f:
            tag, value = f.readline().split()
            if tag != 'energy_kj_mol':
                raise ValueError('bad candidate')
            candidates.append((case['accuracy'], float(value), np.loadtxt(f), path))
    paths = [args.control, args.precision, old_file, args.fixture/'popc-smoke.prmtop',
             args.fixture/'popc-smoke.inpcrd', Path(__file__).resolve(), WORKER,
             GATE/'RECIPROCAL_RULE_POPC_CONVERGENCE_PROTOCOL.md'] + [x[3] for x in candidates]
    pins = {str(p): sha(p) for p in paths}
    args.work_dir.mkdir(parents=True)
    new_file = args.work_dir/'Reference-1e-10-forces.txt'
    command = [sys.executable, str(WORKER), '--worker', '--fixture', str(args.fixture.resolve()),
               '--output', str(new_file.resolve()), '--platform', 'Reference', '--accuracy', '1e-10']
    started = time.monotonic()
    try:
        proc = subprocess.run(command, capture_output=True, text=True, timeout=180,
                              env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
        result = {'exit_code': proc.returncode, 'seconds': time.monotonic()-started}
        if proc.returncode:
            result['failure'] = proc.stderr[-2000:]
        else:
            reference = json.loads(proc.stdout)
            forces = np.loadtxt(new_file)
            old_forces = np.loadtxt(old_file)
            if sha(new_file) != reference['forces_sha256'] or forces.shape != old_forces.shape:
                raise ValueError('bad reference')
            result['reference'] = reference
            result['reference_1e9_vs_1e10'] = within(previous['reference']['energy'], old_forces,
                                                    reference['energy'], forces)
            result['candidate_vs_1e10'] = []
            for acc, energy, candidate_forces, _ in candidates:
                comparison = within(energy, candidate_forces, reference['energy'], forces)
                comparison['force_components_over_limit'] = int(np.count_nonzero(
                    np.abs(candidate_forces-forces) > 0.01+1e-4*np.abs(forces)))
                result['candidate_vs_1e10'].append({'accuracy': acc, **comparison})
    except subprocess.TimeoutExpired:
        result = {'failure': 'reference exceeded 180 seconds'}
    if any(sha(Path(path)) != value for path, value in pins.items()):
        raise ValueError('inputs changed')
    report = {'schema_version': 1, 'kind': 'posthoc-static-popc-reference-convergence',
              'input_sha256': pins, 'result': result,
              'limitations': 'Same-implementation convergence; original failed control is unchanged.'}
    with args.output.open('x') as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write('\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
