#!/usr/bin/env python3
"""Compare device-required and CPU constrained TIP3P trajectories."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
import validate_popc_source_gromacs as base

ROOT = base.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-engine'
FIXTURE = ROOT/'dev_archive/generated/tip3p-minimized-fixture-20261109'
CPU = ROOT/'dev_archive/generated/tip3p-minimized-trajectories-20261109'
CAPTURE = GATE/'tip3p-minimized-trajectories.json'
PRIOR = GATE/'tip3p-minimized-fixture.json'
PROTOCOL = GATE/'TIP3P_GPU_THRESHOLD_FOLLOWUP.md'
FAILED = GATE/'tip3p-gpu-trajectory-1fs.json'
OUT = ROOT/'dev_archive/generated/tip3p-gpu-threshold-followup-20261109'
BINARY = ROOT/'target/release/examples/phase2_tip3p_molecular_trajectory_gpu'
EXAMPLE = ROOT/'examples/phase2_tip3p_molecular_trajectory_gpu.rs'


def vec(value, shape):
    result = np.asarray(value, dtype=float)
    if result.shape != shape or not np.isfinite(result).all():
        raise ValueError(f'invalid data, expected {shape}')
    return result


def main(dt):
    OUT.mkdir(parents=True, exist_ok=True)
    report_path = GATE/f'tip3p-gpu-threshold-followup-{dt}fs.json'
    stdout_path, stderr_path = OUT/f'{dt}fs.json', OUT/f'{dt}fs.stderr'
    if report_path.exists() or stdout_path.exists() or stderr_path.exists():
        raise FileExistsError('refusing to overwrite a device trajectory')
    fixture, capture = json.loads(PRIOR.read_text()), json.loads(CAPTURE.read_text())
    if fixture['status'] != 'passed' or capture['status'] != 'passed' or json.loads(FAILED.read_text())['status'] != 'failed':
        raise ValueError('minimized fixture or CPU capture has not passed')
    cpu_path = CPU/f'{dt}fs.json'
    expected = next(c for c in capture['cases'] if c['timestep_fs'] == dt)
    if base.sha(cpu_path) != expected['stdout_sha256']:
        raise ValueError('CPU trajectory differs from its hash')
    for p in (FIXTURE/'tip3p.prmtop', FIXTURE/'tip3p.inpcrd'):
        if base.sha(p) != fixture['output_sha256'][str(p)]:
            raise ValueError('fixture differs from its hash')
    paths = [Path(__file__).resolve(), PROTOCOL, FAILED, GATE/'TIP3P_GPU_TRAJECTORY_PROTOCOL.md',
             CAPTURE, PRIOR, cpu_path, BINARY, EXAMPLE,
             FIXTURE/'tip3p.prmtop', FIXTURE/'tip3p.inpcrd', ROOT/'Cargo.lock',
             ROOT/'gumol-gpu/src/lib.rs', ROOT/'gumol-gpu/src/kernels.rs',
             ROOT/'gumol-sim/src/md/synchronized_experimental.rs', ROOT/'gumol-sim/src/md/molecular_scaling.rs']
    pins = {str(p): base.sha(p) for p in paths}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins,
              'timestep_fs': dt, 'timeout_seconds': 300, 'address_space_limit': None}
    try:
        device = subprocess.run(['nvidia-smi', '--query-gpu=name,driver_version,memory.total,compute_cap',
                                 '--format=csv,noheader'], capture_output=True, text=True, check=True, timeout=10)
        report['gpu'] = device.stdout.strip()
        command = [str(BINARY), str(FIXTURE/'tip3p.prmtop'), str(FIXTURE/'tip3p.inpcrd'), str(dt)]
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', RAYON_NUM_THREADS='1')
        started = time.monotonic()
        with stdout_path.open('xb') as stdout, stderr_path.open('xb') as stderr:
            process = subprocess.Popen(command, cwd=OUT, env=env, stdout=stdout, stderr=stderr, stdin=subprocess.DEVNULL)
            timed_out = False
            while True:
                pid, status, usage = os.wait4(process.pid, os.WNOHANG)
                if pid:
                    break
                if time.monotonic()-started >= 300:
                    timed_out = True
                    process.kill()
                    _, status, usage = os.wait4(process.pid, 0)
                    break
                time.sleep(.05)
        report['run'] = {'command': command, 'exit_code': os.waitstatus_to_exitcode(status), 'timed_out': timed_out,
                         'wall_seconds': time.monotonic()-started, 'peak_rss_kib': usage.ru_maxrss,
                         'stdout_sha256': base.sha(stdout_path), 'stderr_sha256': base.sha(stderr_path)}
        if report['run']['exit_code'] != 0 or timed_out:
            raise ValueError(f'GPU run failed: {stderr_path.read_text(errors="replace")[-1500:]}')
        gpu, cpu = json.loads(stdout_path.read_text()), json.loads(cpu_path.read_text())
        if (gpu['atoms'] != 342 or gpu['constraints'] != 342 or gpu['completed_steps'] != 500 or
                gpu['pair_stats'] != [1001, 0, 0] or gpu['coulomb_stats'] != [1001, 0, 0] or
                len(gpu['frames']) != 500 or len(cpu['frames']) != 500):
            raise ValueError('GPU counters or trajectory identity differ')
        maximum = {'position_nm': 0., 'velocity_nm_ps': 0., 'box_nm': 0., 'temperature_k': 0.,
                   'pressure_bar': 0., 'force_kj_mol_nm': 0.}
        first = {}
        for step in range(501):
            a = gpu['frames'][step] if step < 500 else gpu['final_state']
            b = cpu['frames'][step] if step < 500 else cpu['final_state']
            if step < 500 and (a['step'] != step or b['step'] != step):
                raise ValueError('frame identity differs')
            cell = vec(b['box_nm'], (3,))
            delta = vec(a['positions_nm'], (342, 3))-vec(b['positions_nm'], (342, 3))
            delta -= cell*np.rint(delta/cell)
            values = {'position_nm': float(np.max(np.abs(delta))),
                      'velocity_nm_ps': float(np.max(np.abs(vec(a['velocities_nm_ps'], (342, 3))-vec(b['velocities_nm_ps'], (342, 3))))),
                      'box_nm': float(np.max(np.abs(vec(a['box_nm'], (3,))-cell))),
                      'temperature_k': abs(float(a['temperature_k'])-float(b['temperature_k']))}
            limits = {'position_nm': 1e-6, 'velocity_nm_ps': 1e-4, 'box_nm': 1e-8, 'temperature_k': .01}
            if step < 500:
                ap, bp = vec(a['pressure_bar'], (3,)), vec(b['pressure_bar'], (3,))
                af, bf = vec(a['forces_kj_mol_nm'], (342, 3)), vec(b['forces_kj_mol_nm'], (342, 3))
                values['pressure_bar'] = float(np.max(np.abs(ap-bp)))
                values['force_kj_mol_nm'] = float(np.max(np.abs(af-bf)))
                if np.any(np.abs(ap-bp) > .02+1e-5*np.abs(bp)) and 'pressure_bar' not in first:
                    first['pressure_bar'] = step
                if np.any(np.abs(af-bf) > 1e-5+1e-7*np.abs(bf)) and 'force_kj_mol_nm' not in first:
                    first['force_kj_mol_nm'] = step
            for key, value in values.items():
                if not np.isfinite(value):
                    raise ValueError(f'nonfinite {key}')
                maximum[key] = max(maximum[key], value)
                if key in limits and value > limits[key] and key not in first:
                    first[key] = step
        report['comparison'] = {'maximum': maximum, 'first_failed_step': first, 'states_compared': 501,
                                'pair_stats': gpu['pair_stats'], 'coulomb_stats': gpu['coulomb_stats']}
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during comparison')
        if first:
            raise ValueError('one or more GPU/CPU comparison limits failed')
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = str(error)
    report_path.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'timestep_fs', 'gpu', 'run', 'comparison')}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--case', required=True, type=int, choices=(1, 2))
    main(parser.parse_args().case)
