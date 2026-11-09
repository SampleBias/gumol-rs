#!/usr/bin/env python3
"""Exercise the corrected cropped POPC fixture on the required CUDA device."""
import json
import math
import os
from pathlib import Path
import subprocess
import time

import validate_popc_source_gromacs as base

ROOT, GATE = base.ROOT, base.GATE
PRIOR = GATE/'popc-rigid-preparation-fix-20261109.json'
PROTOCOL = GATE/'POPC_RIGID_FIXTURE_GPU_SMOKE_PROTOCOL.md'
FIXTURE = ROOT/'dev_archive/generated/popc-rigid-preparation-fix-20261109/fixture'
TOP, CRD = FIXTURE/'popc-smoke.prmtop', FIXTURE/'popc-smoke.inpcrd'
BINARY = ROOT/'target/release/examples/phase2_popc_gpu_thermostat_smoke'
EXAMPLE = ROOT/'examples/phase2_popc_gpu_thermostat_smoke.rs'
OUT = ROOT/'dev_archive/generated/popc-rigid-fixture-gpu-smoke-20261109'
REPORT = GATE/'popc-rigid-fixture-gpu-smoke-20261109.json'


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite existing result')
    prior = json.loads(PRIOR.read_text())
    if (prior['status'] != 'passed' or base.sha(TOP) != prior['fixture']['topology_sha256'] or
            base.sha(CRD) != prior['fixture']['coordinates_sha256']):
        raise ValueError('corrected preparation or fixture hash differs')
    OUT.mkdir(parents=True)
    paths = [Path(__file__).resolve(), PROTOCOL, PRIOR, TOP, CRD, BINARY, EXAMPLE,
             ROOT/'gumol-sim/src/md/synchronized_experimental.rs', ROOT/'gumol-sim/src/md/constraints.rs',
             ROOT/'gumol-sim/src/md/molecular_scaling.rs', ROOT/'gumol-gpu/src/lib.rs',
             ROOT/'gumol-gpu/src/kernels.rs', ROOT/'gumol-core/src/energy/global/pme.rs', ROOT/'Cargo.lock']
    pins = {str(p): base.sha(p) for p in paths}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins,
              'timeout_seconds': 180, 'address_space_limit': None}
    try:
        gpu = subprocess.run(['nvidia-smi', '--query-gpu=name,driver_version,memory.total,compute_cap',
                              '--format=csv,noheader'], capture_output=True, text=True, check=True, timeout=10)
        report['gpu'] = gpu.stdout.strip()
        command = [str(BINARY), str(TOP), str(CRD)]
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        start = time.monotonic()
        with (OUT/'stdout.json').open('xb') as stdout, (OUT/'stderr.txt').open('xb') as stderr:
            process = subprocess.Popen(command, stdout=stdout, stderr=stderr, env=env)
            timed_out = False
            while True:
                pid, status, usage = os.wait4(process.pid, os.WNOHANG)
                if pid:
                    break
                if time.monotonic()-start >= 180:
                    timed_out = True
                    process.kill()
                    _, status, usage = os.wait4(process.pid, 0)
                    break
                time.sleep(.05)
        report['run'] = {'command': command, 'exit_code': os.waitstatus_to_exitcode(status),
                         'timed_out': timed_out, 'wall_seconds': time.monotonic()-start,
                         'peak_rss_kib': usage.ru_maxrss, 'stdout_sha256': base.sha(OUT/'stdout.json'),
                         'stderr_sha256': base.sha(OUT/'stderr.txt')}
        report['stderr'] = (OUT/'stderr.txt').read_text(errors='replace')[-3000:]
        if report['run']['exit_code'] != 0 or timed_out:
            raise ValueError('GPU compatibility step failed or timed out')
        data = json.loads((OUT/'stdout.json').read_text())
        if (data['atoms'] != 8273 or data['constraints'] != 6505 or len(data['frames']) != 10 or
                data['pair_stats'] != [11, 0, 0] or data['coulomb_stats'] != [11, 0, 0] or
                not math.isfinite(data['initial_temperature_k']) or abs(data['initial_temperature_k']-303.15) > 5):
            raise ValueError('constraint, temperature, step or GPU counters differ')
        for index, frame in enumerate(data['frames'], start=1):
            if frame['step'] != index or not math.isfinite(frame['temperature_k']) or frame['temperature_k'] <= 0:
                raise ValueError('invalid step or temperature')
            for key in ('pressure_bar', 'scale', 'cell_nm'):
                if len(frame[key]) != 3 or any(not math.isfinite(x) for x in frame[key]):
                    raise ValueError(f'invalid {key}')
            if any(x <= 0 for key in ('scale', 'cell_nm') for x in frame[key]):
                raise ValueError('invalid scale or cell')
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during diagnostic')
        report['measurements'] = data
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = str(error)
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'gpu', 'run', 'measurements')}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
