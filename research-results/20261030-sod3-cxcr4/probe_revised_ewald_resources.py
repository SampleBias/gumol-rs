#!/usr/bin/env python3
"""Measure a pinned Ewald research binary under bounded per-process resources."""
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import resource
import signal
import subprocess
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
ARCHIVE = ROOT / 'dev_archive/generated/ewald-revised-rule-20261108'
REPORT = GATE / 'ewald-revised-resource-probe.json'
PRIOR = GATE / 'ewald-revised-heldout.json'
PROTOCOL = GATE / 'EWALD_RESOURCE_PROBE_PROTOCOL.md'
BINARY = ARCHIVE / 'binaries/revised-candidate'
FIXTURE = ARCHIVE / 'gumol-ewald-unseen-states-20261108/13061'
TOP = FIXTURE / 'popc-smoke.prmtop'
CRD = FIXTURE / 'popc-smoke.inpcrd'
TIME_LIMIT = 60
ADDRESS_LIMIT = 1536 * 1024 * 1024
RSS_LIMIT_KIB = 512 * 1024


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def limit_address_space():
    resource.setrlimit(resource.RLIMIT_AS, (ADDRESS_LIMIT, ADDRESS_LIMIT))


def run_once(env):
    command = [str(BINARY), str(TOP), str(CRD), '1e-5']
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        start = time.monotonic()
        child = subprocess.Popen(command, stdout=out, stderr=err, env=env,
                                 preexec_fn=limit_address_space)
        timed_out = False
        while True:
            pid, status, usage = os.wait4(child.pid, os.WNOHANG)
            if pid:
                break
            if time.monotonic() - start >= TIME_LIMIT:
                timed_out = True
                os.kill(child.pid, signal.SIGKILL)
                _, status, usage = os.wait4(child.pid, 0)
                break
            time.sleep(0.05)
        elapsed = time.monotonic() - start
        child.returncode = os.waitstatus_to_exitcode(status)
        out.seek(0)
        stdout = out.read()
        err.seek(0)
        stderr = err.read().decode('utf-8', errors='replace')
    match = re.search(r'alpha_per_angstrom ([0-9.eE+-]+) kmax (\d+)', stderr)
    valid_output = False
    try:
        lines = stdout.decode('utf-8').splitlines()
        energy = lines[0].split()
        forces = [line.split() for line in lines[1:]]
        valid_output = (len(energy) == 2 and energy[0] == 'energy_kj_mol'
                        and math.isfinite(float(energy[1])) and len(forces) == 8273
                        and all(len(row) == 3 and all(math.isfinite(float(x)) for x in row)
                                for row in forces))
    except (UnicodeDecodeError, ValueError, IndexError):
        pass
    return {'command': command, 'exit_code': child.returncode, 'timed_out': timed_out,
            'wall_seconds': elapsed, 'peak_rss_kib': usage.ru_maxrss,
            'stdout_sha256': hashlib.sha256(stdout).hexdigest(),
            'stderr_sha256': hashlib.sha256(stderr.encode()).hexdigest(),
            'parameters': match.group(0) if match else None,
            'kmax': int(match.group(2)) if match else None,
            'valid_output': valid_output, 'stderr_tail': stderr[-2000:]}


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    prior = json.loads(PRIOR.read_text())
    prior_pins = prior['input_sha256']
    expected = {
        BINARY: prior_pins['/tmp/gumol-ewald-revised-target/release/examples/phase2_elongated_ewald'],
        TOP: prior_pins['/tmp/gumol-ewald-unseen-states-20261108/13061/popc-smoke.prmtop'],
        CRD: prior_pins['/tmp/gumol-ewald-unseen-states-20261108/13061/popc-smoke.inpcrd'],
    }
    pins = {str(p): sha(p) for p in [*expected, PRIOR, PROTOCOL, Path(__file__).resolve()]}
    if prior['status'] != 'passed' or any(pins[str(p)] != h for p, h in expected.items()):
        raise ValueError('prior evidence or input hashes do not match')
    expected_output = next(c for c in prior['cases'] if c['seed'] == 13061)['arms']['revised']['stdout_sha256']
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    attempts = []
    failure = None
    try:
        for _ in range(2):
            attempts.append(run_once(env))
        if any(sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('a pinned input changed during the probe')
    except Exception as exc:
        failure = {'type': type(exc).__name__, 'message': str(exc)}
    passed = (failure is None and len(attempts) == 2 and all(
        x['exit_code'] == 0 and not x['timed_out'] and x['valid_output']
        and x['kmax'] == 43 and x['stdout_sha256'] == expected_output
        and x['peak_rss_kib'] < RSS_LIMIT_KIB and x['wall_seconds'] < TIME_LIMIT
        for x in attempts))
    report = {'schema_version': 1, 'status': 'passed' if passed else 'failed',
              'failure': failure, 'host': platform.platform(), 'machine': platform.machine(),
              'limits': {'wall_seconds': TIME_LIMIT, 'address_space_bytes': ADDRESS_LIMIT,
                         'peak_rss_kib': RSS_LIMIT_KIB},
              'threads': {'RAYON_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'},
              'expected_stdout_sha256': expected_output, 'input_sha256': pins,
              'attempts': attempts,
              'limitations': 'One reused cropped POPC state and host; not a production budget or scientific validation.'}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps({'status': report['status'], 'failure': failure, 'attempts': attempts}, indent=2))
    if not passed:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
