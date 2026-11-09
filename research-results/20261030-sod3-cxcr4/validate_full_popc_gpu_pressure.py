#!/usr/bin/env python3
"""Run a bounded device-required molecular-pressure diagnostic on full POPC."""
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
import validate_popc_source_gromacs as base

ROOT, GATE = base.ROOT, base.GATE
PROTOCOL = GATE/'FULL_POPC_GPU_PRESSURE_WATER_FOLLOWUP.md'
PRIOR = GATE/'popc-full-gpu-gromacs.json'
FAIL = GATE/'full-popc-gpu-pressure-20261109.json'
AUDIT = GATE/'rigid-water-audit-serialization-followup-20261109.json'
OUT = ROOT/'dev_archive/generated/full-popc-gpu-pressure-water-followup-20261109'
REPORT = GATE/'full-popc-gpu-pressure-water-followup-20261109.json'
BINARY = ROOT/'target/release/examples/phase2_full_popc_gpu_pressure'
EXAMPLE = ROOT/'examples/phase2_full_popc_gpu_pressure.rs'


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('use a new output and report, preserving earlier attempts')
    prior = json.loads(PRIOR.read_text())
    if prior['status'] != 'passed':
        raise ValueError('full POPC static GPU reference has not passed')
    if json.loads(FAIL.read_text())['status'] != 'failed' or json.loads(AUDIT.read_text())['status'] != 'passed':
        raise ValueError('the prior failure or the passing rigid-water audit is missing')
    for path in (base.AMBER, base.CRD):
        if base.sha(path) != prior['input_sha256'][str(path)]:
            raise ValueError(f'static-reference input changed: {path}')
    OUT.mkdir(parents=True)
    files = [Path(__file__).resolve(), PROTOCOL, PRIOR, FAIL, AUDIT, BINARY, EXAMPLE, base.AMBER, base.CRD,
             ROOT/'gumol-sim/src/md/synchronized_experimental.rs', ROOT/'gumol-sim/src/md/constraints.rs',
             ROOT/'gumol-sim/src/md/molecular_scaling.rs', ROOT/'gumol-gpu/src/lib.rs',
             ROOT/'gumol-gpu/src/kernels.rs', ROOT/'gumol-core/src/energy/global/pme.rs', ROOT/'Cargo.lock']
    pins = {str(p): base.sha(p) for p in files}
    report = {'schema_version': 1, 'status': 'failed', 'input_sha256': pins, 'failure': None,
              'timeout_seconds': 300, 'address_space_limit': None}
    try:
        gpu = subprocess.run(['nvidia-smi', '--query-gpu=name,driver_version,memory.total,compute_cap',
                              '--format=csv,noheader'], capture_output=True, text=True, check=True, timeout=10)
        report['gpu'] = gpu.stdout.strip()
        command = [str(BINARY), str(base.AMBER), str(base.CRD)]
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        start = time.monotonic()
        with (OUT/'stdout.json').open('xb') as stdout, (OUT/'stderr.txt').open('xb') as stderr:
            child = subprocess.Popen(command, stdout=stdout, stderr=stderr, env=env)
            timed_out = False
            while True:
                pid, status, usage = os.wait4(child.pid, os.WNOHANG)
                if pid:
                    break
                if time.monotonic()-start >= 300:
                    timed_out = True
                    child.kill()
                    _, status, usage = os.wait4(child.pid, 0)
                    break
                time.sleep(.05)
        report['run'] = {'command': command, 'exit_code': os.waitstatus_to_exitcode(status),
                         'timed_out': timed_out, 'wall_seconds': time.monotonic()-start,
                         'peak_rss_kib': usage.ru_maxrss, 'stdout_sha256': base.sha(OUT/'stdout.json'),
                         'stderr_sha256': base.sha(OUT/'stderr.txt')}
        report['stderr'] = (OUT/'stderr.txt').read_text(errors='replace')[-5000:]
        if report['run']['exit_code'] != 0 or timed_out:
            raise ValueError('device diagnostic failed or exceeded the time limit')
        data = json.loads((OUT/'stdout.json').read_text())
        for name in ('positions_nm', 'velocities_nm_ps'):
            values = np.asarray(data.pop(name), dtype=float)
            if values.shape != (32512, 3) or not np.isfinite(values).all():
                raise ValueError(f'invalid {name}')
        if (data['atoms'] != 32512 or data['constraints'] != 25856 or data['completed_steps'] != 1 or
                data['pair_stats'] != [2, 0, 0] or data['coulomb_stats'] != [2, 0, 0]):
            raise ValueError('wrong constraints, step count or GPU execution counters')
        if any(base.sha(path) != pins[str(path)] for path in files):
            raise ValueError('input changed during calculation')
        report['measurements'] = data
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'gpu', 'run', 'stderr', 'measurements')}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
