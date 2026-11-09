#!/usr/bin/env python3
"""Bounded, device-required POPC thermostat and pressure compatibility run."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
OUT = ROOT/'dev_archive/generated/popc-gpu-virial-efficiency-20261108'
REPORT = GATE/'popc-gpu-virial-efficiency.json'
BINARY = ROOT/'target/release/examples/phase2_popc_gpu_thermostat_smoke'
FIXTURE = ROOT/'dev_archive/generated/ewald-revised-rule-20261108/gumol-ewald-unseen-states-20261108/13061'
TOP, CRD = FIXTURE/'popc-smoke.prmtop', FIXTURE/'popc-smoke.inpcrd'
PRIOR = GATE/'popc-amber-gpu-strict.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite previous run')
    prior = json.loads(PRIOR.read_text())
    if prior['status'] != 'passed':
        raise ValueError('prior GPU force comparison failed')
    for path in (TOP, CRD):
        if prior['inputs_sha256'][str(path.relative_to(ROOT))] != sha(path):
            raise ValueError('POPC fixture differs from prior comparison')
    old = json.loads((GATE/'popc-gpu-projected-temperature.json').read_text())
    if old['status'] != 'passed':
        raise ValueError('projected-temperature baseline failed')
    previous = ROOT/'dev_archive/generated/phase2-before-virial-efficiency-20261108'
    for name, saved in (('gumol-sim/src/md/synchronized_experimental.rs', previous/'synchronized_experimental.rs'),
                        ('target/release/examples/phase2_popc_gpu_thermostat_smoke', previous/'phase2_popc_gpu_thermostat_smoke')):
        if old['inputs_sha256'][name] != sha(saved):
            raise ValueError(f'previous source or binary changed: {name}')
    OUT.mkdir(parents=True)
    files = [Path(__file__).resolve(), GATE/'POPC_GPU_THERMOSTAT_SMOKE_PROTOCOL.md',
             GATE/'POPC_GPU_PROJECTED_TEMPERATURE_PROTOCOL.md', GATE/'popc-gpu-thermostat-smoke.json',
             GATE/'MOLECULAR_VIRIAL_EFFICIENCY_PROTOCOL.md', GATE/'popc-gpu-projected-temperature.json',
             GATE/'popc-before-virial-efficiency-validator.py.txt',
             previous/'synchronized_experimental.rs', previous/'phase2_popc_gpu_thermostat_smoke',
             GATE/'popc-before-projected-temperature.rs.txt', GATE/'popc-before-projected-temperature-validator.py.txt', PRIOR,
             BINARY, ROOT/'examples/phase2_popc_gpu_thermostat_smoke.rs', TOP, CRD, ROOT/'Cargo.lock',
             ROOT/'gumol-sim/src/md/synchronized_experimental.rs', ROOT/'gumol-sim/src/md/molecular_scaling.rs',
             ROOT/'gumol-sim/src/md/constraints.rs', ROOT/'gumol-core/src/energy/global/pme.rs',
             ROOT/'gumol-core/src/energy/functions.rs', ROOT/'gumol-gpu/src/lib.rs',
             ROOT/'gumol-gpu/src/kernels.rs', ROOT/'gumol-input/src/amber.rs']
    pins = {str(p.relative_to(ROOT)): sha(p) for p in files}
    report = {'schema_version': 1, 'status': 'incomplete', 'inputs_sha256': pins,
              'timeout_seconds': 180, 'address_space_limit': None, 'failure': None}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    start = time.monotonic()
    try:
        gpu = subprocess.run(['nvidia-smi', '--query-gpu=name,driver_version,memory.total,compute_cap',
                              '--format=csv,noheader'], text=True, capture_output=True, check=True, timeout=10)
        report['gpu'] = gpu.stdout.strip()
        command = [str(BINARY), str(TOP), str(CRD)]
        with (OUT/'stdout.txt').open('xb') as stdout, (OUT/'stderr.txt').open('xb') as stderr:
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
                         'timed_out': timed_out, 'seconds': time.monotonic()-start,
                         'peak_rss_kib': usage.ru_maxrss, 'stdout_sha256': sha(OUT/'stdout.txt'),
                         'stderr_sha256': sha(OUT/'stderr.txt')}
        report['stderr'] = (OUT/'stderr.txt').read_text(errors='replace')
        if report['run']['exit_code'] != 0 or timed_out:
            raise RuntimeError('device diagnostic failed or timed out')
        result = json.loads((OUT/'stdout.txt').read_text())
        if (result['atoms'] != 8273 or result['constraints'] != 6505 or len(result['frames']) != 10
                or result['pair_stats'] != [11, 0, 0] or result['coulomb_stats'] != [11, 0, 0]):
            raise ValueError('missing steps or GPU execution')
        if not abs(result['initial_temperature_k'] - 303.15) <= 5.0:
            raise ValueError('initial projected temperature outside limit')
        limits = {'temperature_k': 1e-7, 'pressure_bar': 1e-5, 'cell_nm': 1e-9, 'scale': 1e-10}
        maximum = {key: 0.0 for key in limits}
        for current, baseline in zip(result['frames'], old['result']['frames']):
            if current['step'] != baseline['step']:
                raise ValueError('step mismatch')
            for key, limit in limits.items():
                x = current[key] if isinstance(current[key], list) else [current[key]]
                y = baseline[key] if isinstance(baseline[key], list) else [baseline[key]]
                if len(x) != len(y):
                    raise ValueError(f'shape mismatch: {key}')
                difference = max(abs(a-b) for a, b in zip(x, y))
                maximum[key] = max(maximum[key], difference)
                if difference > limit:
                    raise ValueError(f'{key} changed by {difference}, limit {limit}')
        report['prior_comparison'] = {'maximum': maximum, 'limits': limits}
        if any(sha(path) != pins[str(path.relative_to(ROOT))] for path in files):
            raise ValueError('input changed during calculation')
        report['result'] = result
        report['status'] = 'passed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'gpu', 'run', 'stderr', 'result')}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
