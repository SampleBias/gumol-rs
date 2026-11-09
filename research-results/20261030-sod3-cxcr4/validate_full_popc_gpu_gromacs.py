#!/usr/bin/env python3
"""Device-required full POPC forces against the original-topology reference."""
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
import validate_popc_source_gromacs as base

ROOT, GATE = base.ROOT, base.GATE
PRIOR = GATE/'popc-source-gromacs-fine-followup.json'
ORIGINAL = GATE/'popc-source-gromacs-residue-followup.json'
PROTOCOL = GATE/'POPC_FULL_GPU_GROMACS_PROTOCOL.md'
OUT = ROOT/'dev_archive/generated/popc-full-gpu-gromacs-20261108'
REPORT = GATE/'popc-full-gpu-gromacs.json'
BINARY = ROOT/'target/release/examples/phase2_full_popc_gpu_reference'
FINE = ROOT/'dev_archive/generated/popc-source-gromacs-fine-followup-20261108/fine'
CPU = ROOT/'dev_archive/generated/popc-source-gromacs-residue-followup-20261108/gumol.stdout'


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite prior run')
    previous = json.loads(PRIOR.read_text())
    original = json.loads(ORIGINAL.read_text())
    if previous['status'] != 'passed' or original['status'] != 'failed':
        raise ValueError('missing passing finer reference or retained initial failure')
    for report in (previous, original):
        for key in ('input_sha256', 'output_sha256'):
            for name, digest in report[key].items():
                if base.sha(Path(name)) != digest:
                    raise ValueError(f'prior evidence changed: {name}')
    OUT.mkdir(parents=True)
    files = [Path(__file__).resolve(), Path(base.__file__).resolve(), PRIOR, ORIGINAL, PROTOCOL,
             BINARY, ROOT/'examples/phase2_full_popc_gpu_reference.rs', base.AMBER, base.CRD, CPU,
             FINE/'forces.xvg', FINE/'energy.xvg', ROOT/'gumol-gpu/src/lib.rs',
             ROOT/'gumol-gpu/src/kernels.rs', ROOT/'gumol-gpu/src/coulomb.rs',
             ROOT/'gumol-input/src/amber.rs', ROOT/'gumol-core/src/energy/functions.rs',
             ROOT/'gumol-core/src/energy/global/pme.rs', ROOT/'Cargo.lock']
    pins = {str(path): base.sha(path) for path in files}
    report = {'schema_version': 1, 'status': 'incomplete', 'input_sha256': pins,
              'timeout_seconds': 240, 'address_space_limit': None, 'failure': None}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    try:
        gpu = subprocess.run(['nvidia-smi', '--query-gpu=name,driver_version,memory.total,compute_cap',
                              '--format=csv,noheader'], text=True, capture_output=True, check=True, timeout=10)
        report['gpu'] = gpu.stdout.strip()
        start = time.monotonic()
        command = [str(BINARY), str(base.AMBER), str(base.CRD)]
        with (OUT/'stdout.txt').open('xb') as stdout, (OUT/'stderr.txt').open('xb') as stderr:
            child = subprocess.Popen(command, stdout=stdout, stderr=stderr, env=env)
            timed_out = False
            while True:
                pid, status, usage = os.wait4(child.pid, os.WNOHANG)
                if pid:
                    break
                if time.monotonic()-start >= 240:
                    timed_out = True
                    child.kill()
                    _, status, usage = os.wait4(child.pid, 0)
                    break
                time.sleep(.05)
        report['run'] = {'command': command, 'exit_code': os.waitstatus_to_exitcode(status),
                         'timed_out': timed_out, 'seconds': time.monotonic()-start,
                         'peak_rss_kib': usage.ru_maxrss, 'stdout_sha256': base.sha(OUT/'stdout.txt'),
                         'stderr_sha256': base.sha(OUT/'stderr.txt')}
        report['stderr'] = (OUT/'stderr.txt').read_text(errors='replace')[-5000:]
        if report['run']['exit_code'] != 0 or timed_out:
            raise RuntimeError('device diagnostic failed or timed out')
        output = json.loads((OUT/'stdout.txt').read_text())
        if (output['atoms'] != 32512 or output['pair_stats'] != [1, 0, 0]
                or output['coulomb_stats'] != [1, 0, 0]):
            raise ValueError('missing GPU execution')
        _, cpu = base.gumol_values(CPU)
        _, reference = base.gromacs_values(FINE)
        device = np.asarray(output.pop('forces_kj_mol_nm'), dtype=float)
        report['measurements'] = output
        report['against_cpu'] = base.compare(device, cpu, 1e-5, 1e-7)
        report['against_gromacs'] = base.compare(device, reference, .01, 1e-4)
        if any(base.sha(path) != pins[str(path)] for path in files):
            raise ValueError('input changed during calculation')
        report['status'] = 'passed' if (report['against_cpu']['components_over_limit'] == 0 and
                                        report['against_gromacs']['components_over_limit'] == 0) else 'failed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    with REPORT.open('x') as file:
        json.dump(report, file, indent=2, allow_nan=False)
        file.write('\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'gpu', 'run', 'stderr',
          'measurements', 'against_cpu', 'against_gromacs')}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
