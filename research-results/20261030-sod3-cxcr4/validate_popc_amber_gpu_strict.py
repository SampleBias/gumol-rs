#!/usr/bin/env python3
"""Repeat the POPC GPU checks after strict Coulomb fallback handling changed."""
import json
import os
from pathlib import Path
import resource
import subprocess
import time

import validate_popc_amber_gpu as base

REPORT = base.GATE/'popc-amber-gpu-strict.json'
PRESERVED = base.ROOT/'dev_archive/generated/phase2-popc-gpu-before-strict-20261108'


def main():
    if REPORT.exists():
        raise FileExistsError(REPORT)
    prior = json.loads(base.REPORT.read_text())
    related = json.loads((base.GATE/'popc-amber-gpu-related.json').read_text())
    if prior['status'] != 'passed' or related['status'] != 'passed':
        raise ValueError('prior GPU comparisons failed')
    replacements = {'target/release/examples/phase2_popc_amber_gpu': PRESERVED/'phase2_popc_amber_gpu',
                    'gumol-gpu/src/lib.rs': PRESERVED/'gpu-lib.rs'}
    for name, digest in prior['inputs_sha256'].items():
        if base.sha(replacements.get(name, base.ROOT/name)) != digest:
            raise ValueError(f'prior evidence changed: {name}')
    for name, digest in related['inputs_sha256'].items():
        if base.sha(base.ROOT/name) != digest:
            raise ValueError(f'related evidence changed: {name}')
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    inputs = [base.BINARY, base.ROOT/'gumol-gpu/src/lib.rs', base.REPORT,
              base.GATE/'popc-amber-gpu-related.json', base.GATE/'POPC_AMBER_GPU_STRICT_PROTOCOL.md',
              Path(__file__).resolve(), *replacements.values()]
    report = {'schema_version': 1, 'status': 'incomplete', 'cases': []}
    try:
        for seed in (13061, 13079, 13093):
            fixture = base.ARCHIVE/f'gumol-ewald-unseen-states-20261108/{seed}'
            ref = base.ARCHIVE/f'gumol-ewald-revised-heldout-20261108/{seed}/reference-1e-10.txt'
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
