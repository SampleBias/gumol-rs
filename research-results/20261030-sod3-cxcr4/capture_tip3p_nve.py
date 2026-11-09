#!/usr/bin/env python3
"""Capture bounded fixed-cell TIP3P NVE energy diagnostics."""
import argparse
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
PROTOCOL = GATE/'TIP3P_NVE_PROTOCOL.md'
OUT = ROOT/'dev_archive/generated/tip3p-nve-capture-20261109'
BINARY = ROOT/'target/release/examples/phase2_tip3p_nve'


def main(dt):
    OUT.mkdir(parents=True, exist_ok=True)
    report_path = GATE/f'tip3p-nve-capture-{dt}fs.json'
    stdout_path, stderr_path = OUT/f'{dt}fs.json', OUT/f'{dt}fs.stderr'
    if report_path.exists() or stdout_path.exists() or stderr_path.exists():
        raise FileExistsError('refusing to overwrite an NVE attempt')
    prior = json.loads(PRIOR.read_text())
    if prior['status'] != 'passed':
        raise ValueError('minimized water fixture has not passed its integrity audit')
    for path in (FIXTURE/'tip3p.prmtop', FIXTURE/'tip3p.inpcrd'):
        if base.sha(path) != prior['output_sha256'][str(path)]:
            raise ValueError('fixture differs from prior hash')
    paths = [Path(__file__).resolve(), PROTOCOL, PRIOR, BINARY, ROOT/'examples/phase2_tip3p_nve.rs',
             FIXTURE/'tip3p.prmtop', FIXTURE/'tip3p.inpcrd', ROOT/'gumol-sim/src/md/integrators.rs',
             ROOT/'gumol-sim/src/md/constraints.rs', ROOT/'gumol-core/src/energy/global/pme.rs', ROOT/'Cargo.lock']
    pins = {str(p): base.sha(p) for p in paths}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins, 'timestep_fs': dt}
    try:
        def limit():
            resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
        command = [str(BINARY), str(FIXTURE/'tip3p.prmtop'), str(FIXTURE/'tip3p.inpcrd'), str(dt)]
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', RAYON_NUM_THREADS='1')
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
        report['run'] = {'command': command, 'exit_code': os.waitstatus_to_exitcode(status),
                         'timed_out': timed_out, 'wall_seconds': time.monotonic()-start, 'peak_rss_kib': usage.ru_maxrss,
                         'stdout_sha256': base.sha(stdout_path), 'stderr_sha256': base.sha(stderr_path)}
        if report['run']['exit_code'] != 0 or timed_out:
            raise ValueError(f'NVE capture failed: {stderr_path.read_text(errors="replace")[-1500:]}')
        data = json.loads(stdout_path.read_text())
        if (data['atoms'] != 342 or data['waters'] != 114 or data['constraints'] != 342 or
                data['timestep_fs'] != dt or data['completed_steps'] != 5000 or len(data['frames']) != 501 or
                any(frame['step'] != 10*i for i, frame in enumerate(data['frames'])) or
                abs(data['frames'][0]['temperature_k']-303.15) > 1e-6 or
                not (data['ewald_alpha_per_nm'] > 0)):
            raise ValueError('NVE capture identity differs')
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during capture')
        report['status'] = 'passed'
        report['summary'] = {'frames': 501, 'completed_steps': 5000, 'alpha_per_nm': data['ewald_alpha_per_nm'],
                             'initial_temperature_k': data['frames'][0]['temperature_k']}
    except Exception as error:
        report['failure'] = str(error)
    report_path.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'timestep_fs', 'run', 'summary')}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--case', type=int, required=True, choices=(1, 2))
    main(parser.parse_args().case)
