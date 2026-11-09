#!/usr/bin/env python3
"""Device-required WALP23/POPC forces against CPU and assembled reference."""
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
import validate_popc_source_gromacs as hash_tools
import validate_walp23_popc_static as prior_tool
import validate_walp23_water as checks

ROOT, GATE = hash_tools.ROOT, hash_tools.GATE
PRIOR = GATE/'walp23-popc-static-reference.json'
PROTOCOL = GATE/'WALP23_POPC_GPU_STATIC_PROTOCOL.md'
OUT = ROOT/'dev_archive/generated/walp23-popc-gpu-20261108'
REPORT = GATE/'walp23-popc-gpu.json'
BINARY = ROOT/'target/release/examples/phase2_walp23_popc_gpu_reference'


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite prior result')
    prior = json.loads(PRIOR.read_text())
    if prior['status'] != 'passed':
        raise ValueError('independent CPU comparison did not pass')
    for key in ('input_sha256', 'output_sha256'):
        for name, digest in prior[key].items():
            if hash_tools.sha(Path(name)) != digest:
                raise ValueError(f'prior evidence changed: {name}')
    OUT.mkdir(parents=True)
    files = [Path(__file__).resolve(), PROTOCOL, PRIOR, Path(prior_tool.__file__).resolve(), BINARY,
             ROOT/'examples/phase2_walp23_popc_gpu_reference.rs', prior_tool.ASSEMBLY/'walp23-popc.prmtop',
             prior_tool.ASSEMBLY/'walp23-popc.inpcrd', prior_tool.OUT/'reference-1e-10.npz',
             prior_tool.OUT/'gumol.stdout', ROOT/'gumol-gpu/src/lib.rs', ROOT/'gumol-gpu/src/kernels.rs',
             ROOT/'gumol-gpu/src/coulomb.rs', ROOT/'gumol-input/src/amber.rs',
             ROOT/'gumol-core/src/energy/global/pme.rs', ROOT/'Cargo.lock']
    pins = {str(p): hash_tools.sha(p) for p in files}
    report = {'schema_version': 1, 'status': 'incomplete', 'failure': None, 'input_sha256': pins,
              'timeout_seconds': 240, 'address_space_limit': None}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    try:
        gpu = subprocess.run(['nvidia-smi', '--query-gpu=name,driver_version,memory.total,compute_cap',
                              '--format=csv,noheader'], capture_output=True, text=True, check=True, timeout=10)
        report['gpu'] = gpu.stdout.strip()
        command = [str(BINARY), str(prior_tool.ASSEMBLY/'walp23-popc.prmtop'), str(prior_tool.ASSEMBLY/'walp23-popc.inpcrd')]
        start = time.monotonic()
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
                         'peak_rss_kib': usage.ru_maxrss, 'stdout_sha256': hash_tools.sha(OUT/'stdout.txt'),
                         'stderr_sha256': hash_tools.sha(OUT/'stderr.txt')}
        report['stderr'] = (OUT/'stderr.txt').read_text(errors='replace')[-5000:]
        if report['run']['exit_code'] != 0 or timed_out:
            raise RuntimeError('GPU diagnostic failed or timed out')
        output = json.loads((OUT/'stdout.txt').read_text())
        n = 30976
        if output['atoms'] != n or output['pair_stats'] != [1, 0, 0] or output['coulomb_stats'] != [1, 0, 0]:
            raise ValueError('device execution was missing')
        device = np.asarray(output.pop('forces_kj_mol_nm'), dtype=float)
        _, cpu = prior_tool.parse_gumol(n)
        reference = np.load(prior_tool.OUT/'reference-1e-10.npz')['forces']
        report['measurements'] = output
        report['against_cpu'] = checks.compare(device, cpu, n, 1e-5, 1e-7)
        report['against_openmm'] = checks.compare(device, reference, n, .01, 1e-4)
        if any(hash_tools.sha(path) != pins[str(path)] for path in files):
            raise ValueError('input changed during calculation')
        report['status'] = 'passed' if (report['against_cpu']['components_over_limit'] == 0 and
                                        report['against_openmm']['components_over_limit'] == 0) else 'failed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'gpu', 'run', 'stderr',
          'measurements', 'against_cpu', 'against_openmm')}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
