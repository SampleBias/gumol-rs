#!/usr/bin/env python3
"""Run the bounded device-required POPC static force protocol."""
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import time

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
ARCHIVE = ROOT / 'dev_archive/generated/ewald-revised-rule-20261108'
FIXTURE = ARCHIVE / 'gumol-ewald-unseen-states-20261108/13061'
REFERENCE = ARCHIVE / 'gumol-ewald-revised-heldout-20261108/13061/reference-1e-10.txt'
PRIOR = GATE / 'ewald-revised-heldout.json'
REPORT = GATE / 'popc-amber-gpu-corrected.json'
BINARY = ROOT / 'target/release/examples/phase2_popc_amber_gpu'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if REPORT.exists():
        raise FileExistsError(REPORT)
    previous = json.loads(PRIOR.read_text())
    case = next(item for item in previous['cases'] if item['seed'] == 13061)
    if previous['status'] != 'passed' or not case['reference_convergence']['force_passed']:
        raise ValueError('reference or its convergence did not pass')
    if sha(REFERENCE) != case['references']['1e-10']['forces_sha256']:
        raise ValueError('reference force hash mismatch')
    inputs = [BINARY, FIXTURE/'popc-smoke.prmtop', FIXTURE/'popc-smoke.inpcrd', REFERENCE,
              PRIOR, GATE/'POPC_AMBER_GPU_PROTOCOL.md', GATE/'POPC_AMBER_GPU_FOLLOWUP_PROTOCOL.md',
              GATE/'popc-amber-gpu.json', Path(__file__).resolve(),
              ROOT/'examples/phase2_popc_amber_gpu.rs', ROOT/'gumol-core/src/energy/functions.rs',
              ROOT/'gumol-gpu/src/kernels.rs', ROOT/'gumol-gpu/src/lib.rs',
              ROOT/'gumol-gpu/src/dispatcher.rs', ROOT/'gumol-core/src/sys/interactions.rs',
              ROOT/'gumol-core/src/sys/system.rs', ROOT/'gumol-input/src/amber.rs']
    pins = {str(p.relative_to(ROOT)): sha(p) for p in inputs}
    command = [str(BINARY), str(inputs[1]), str(inputs[2]), str(REFERENCE)]
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    start = time.monotonic()
    report = {'schema_version': 1, 'status': 'incomplete', 'inputs_sha256': pins,
              'command': command, 'timeout_seconds': 180}
    try:
        run = subprocess.run(command, env=env, text=True, capture_output=True, timeout=180)
        report.update(exit_code=run.returncode, stdout=run.stdout, stderr=run.stderr)
        if run.returncode != 0:
            raise ValueError('GPU diagnostic failed')
        report['measurements'] = json.loads(run.stdout)
        if any(sha(path) != pins[str(path.relative_to(ROOT))] for path in inputs):
            raise ValueError('input changed during run')
        report['status'] = 'passed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    report['elapsed_seconds'] = time.monotonic() - start
    report['max_child_rss_kib'] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps(report, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
