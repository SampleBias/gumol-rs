#!/usr/bin/env python3
"""Capture two bounded experimental TIP3P trajectories for reference checking."""
import json
import os
from pathlib import Path
import resource
import subprocess
import time

import validate_popc_source_gromacs as base

ROOT = base.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-engine'
FIXTURE = ROOT/'dev_archive/generated/tip3p-minimized-fixture-20261109'
PRIOR = GATE/'tip3p-minimized-fixture.json'
PROTOCOL = GATE/'TIP3P_TRAJECTORY_PROTOCOL.md'
FOLLOWUP = GATE/'TIP3P_FINER_PME_FOLLOWUP.md'
FAILED = GATE/'tip3p-minimized-independent-reference-1fs.json'
OUT = ROOT/'dev_archive/generated/tip3p-finer-trajectories-20261109'
REPORT = GATE/'tip3p-finer-trajectories.json'
BINARY = ROOT/'target/release/examples/phase2_tip3p_molecular_trajectory_finer'


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite a trajectory attempt')
    prior = json.loads(PRIOR.read_text())
    if prior['status'] != 'passed' or json.loads(FAILED.read_text())['status'] != 'failed':
        raise ValueError('fixture validation has not passed')
    for name in ('tip3p.pdb', 'tip3p.prmtop', 'tip3p.inpcrd'):
        p = FIXTURE/name
        if base.sha(p) != prior['output_sha256'][str(p)]:
            raise ValueError(f'fixture changed: {p}')
    OUT.mkdir(parents=True)
    paths = [Path(__file__).resolve(), PROTOCOL, FOLLOWUP, FAILED, PRIOR, BINARY,
             ROOT/'examples/phase2_tip3p_molecular_trajectory_finer.rs', ROOT/'Cargo.lock',
             ROOT/'gumol-sim/src/md/synchronized_experimental.rs', ROOT/'gumol-sim/src/md/constraints.rs',
             ROOT/'gumol-sim/src/md/molecular_scaling.rs', ROOT/'gumol-core/src/energy/global/pme.rs',
             FIXTURE/'tip3p.prmtop', FIXTURE/'tip3p.inpcrd']
    pins = {str(p): base.sha(p) for p in paths}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins, 'cases': []}
    try:
        def limit():
            resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        for dt in (1, 2):
            command = [str(BINARY), str(FIXTURE/'tip3p.prmtop'), str(FIXTURE/'tip3p.inpcrd'), str(dt)]
            stdout_path, stderr_path = OUT/f'{dt}fs.json', OUT/f'{dt}fs.stderr'
            start = time.monotonic()
            with stdout_path.open('xb') as stdout, stderr_path.open('xb') as stderr:
                process = subprocess.Popen(command, cwd=OUT, env=env, stdout=stdout, stderr=stderr,
                                           stdin=subprocess.DEVNULL, preexec_fn=limit)
                timed_out = False
                while True:
                    pid, status, usage = os.wait4(process.pid, os.WNOHANG)
                    if pid:
                        break
                    if time.monotonic()-start >= 300:
                        timed_out = True
                        process.kill()
                        _, status, usage = os.wait4(process.pid, 0)
                        break
                    time.sleep(.05)
            run = {'timestep_fs': dt, 'command': command, 'exit_code': os.waitstatus_to_exitcode(status),
                   'timed_out': timed_out, 'wall_seconds': time.monotonic()-start,
                   'peak_rss_kib': usage.ru_maxrss, 'stdout_sha256': base.sha(stdout_path),
                   'stderr_sha256': base.sha(stderr_path)}
            report['cases'].append(run)
            if run['exit_code'] != 0 or timed_out:
                raise ValueError(f'{dt} fs trajectory failed: {stderr_path.read_text(errors="replace")[-1500:]}')
            data = json.loads(stdout_path.read_text())
            if (data['atoms'] != 342 or data['waters'] != 114 or data['constraints'] != 342 or
                    data['completed_steps'] != 500 or len(data['frames']) != 500 or data['timestep_fs'] != dt or
                    any(frame['step'] != i for i, frame in enumerate(data['frames'])) or
                    'final_state' not in data or abs(data['frames'][0]['temperature_k']-303.15) > 5):
                raise ValueError(f'{dt} fs trajectory identity differs')
            print(json.dumps({'timestep_fs': dt, 'steps': data['completed_steps'],
                              'wall_seconds': run['wall_seconds']}), flush=True)
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during trajectory capture')
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = str(error)
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'], 'cases': report['cases']}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
