#!/usr/bin/env python3
"""Test two related held-out POPC configurations on the corrected GPU path."""
import json
import os
from pathlib import Path
import resource
import subprocess
import time

import validate_popc_amber_gpu as base

REPORT = base.GATE / 'popc-amber-gpu-related.json'


def main():
    if REPORT.exists():
        raise FileExistsError(REPORT)
    followup = json.loads(base.REPORT.read_text())
    previous = json.loads(base.PRIOR.read_text())
    if followup['status'] != 'passed' or previous['status'] != 'passed':
        raise ValueError('prerequisite comparison failed')
    for name, digest in followup['inputs_sha256'].items():
        if base.sha(base.ROOT/name) != digest:
            raise ValueError(f'corrected source or input changed: {name}')
    protocol = base.GATE/'POPC_AMBER_GPU_RELATED_PROTOCOL.md'
    inputs = [base.REPORT, protocol, Path(__file__).resolve()]
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    report = {'schema_version': 1, 'status': 'incomplete', 'cases': []}
    try:
        for seed in (13079, 13093):
            case = next(item for item in previous['cases'] if item['seed'] == seed)
            fixture = base.ARCHIVE/f'gumol-ewald-unseen-states-20261108/{seed}'
            ref = base.ARCHIVE/f'gumol-ewald-revised-heldout-20261108/{seed}/reference-1e-10.txt'
            if not case['reference_convergence']['force_passed'] or base.sha(ref) != case['references']['1e-10']['forces_sha256']:
                raise ValueError('reference hash or convergence failed')
            top, crd = fixture/'popc-smoke.prmtop', fixture/'popc-smoke.inpcrd'
            inputs.extend([top, crd, ref])
            start = time.monotonic()
            run = subprocess.run([str(base.BINARY), str(top), str(crd), str(ref)], env=env,
                                 text=True, capture_output=True, timeout=180)
            item = {'seed': seed, 'exit_code': run.returncode, 'stdout': run.stdout,
                    'stderr': run.stderr, 'elapsed_seconds': time.monotonic()-start}
            report['cases'].append(item)
            if run.returncode != 0:
                raise ValueError(f'device diagnostic failed: {seed}')
            item['measurements'] = json.loads(run.stdout)
        report['status'] = 'passed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    report['inputs_sha256'] = {str(path.relative_to(base.ROOT)): base.sha(path) for path in inputs}
    report['max_child_rss_kib'] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps(report, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
