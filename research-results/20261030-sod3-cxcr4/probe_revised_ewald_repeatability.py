#!/usr/bin/env python3
"""Numerical follow-up to the failed exact-hash resource probe."""
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import signal
import subprocess
import tempfile
import time

import probe_revised_ewald_resources as initial

GATE = initial.GATE
REPORT = GATE / 'ewald-revised-resource-followup.json'
PROTOCOL = GATE / 'EWALD_RESOURCE_FOLLOWUP_PROTOCOL.md'
FIRST_REPORT = GATE / 'ewald-revised-resource-probe.json'
PRIOR_OUTPUT = initial.ARCHIVE / 'gumol-ewald-revised-heldout-20261108/13061/revised.txt'
REF_OUTPUT = initial.ARCHIVE / 'gumol-ewald-revised-heldout-20261108/13061/reference-1e-10.txt'


def values(data, tagged):
    lines = data.decode('utf-8').splitlines()
    energy = None
    if tagged:
        tag, energy_text = lines.pop(0).split()
        if tag != 'energy_kj_mol':
            raise ValueError('unexpected energy label')
        energy = float(energy_text)
    rows = [[float(v) for v in row.split()] for row in lines]
    if (len(rows) != 8273 or any(len(row) != 3 for row in rows)
            or any(not math.isfinite(v) for row in rows for v in row)
            or (tagged and not math.isfinite(energy))):
        raise ValueError('invalid numerical output')
    return energy, rows


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    first = json.loads(FIRST_REPORT.read_text())
    prior = json.loads(initial.PRIOR.read_text())
    case = next(c for c in prior['cases'] if c['seed'] == 13061)
    files = [initial.BINARY, initial.TOP, initial.CRD, initial.PRIOR,
             FIRST_REPORT, PROTOCOL, Path(__file__).resolve(), PRIOR_OUTPUT, REF_OUTPUT]
    pins = {str(p): initial.sha(p) for p in files}
    if (first['status'] != 'failed' or any(pins[str(p)] != first['input_sha256'][str(p)]
            for p in [initial.BINARY, initial.TOP, initial.CRD, initial.PRIOR])
            or pins[str(PRIOR_OUTPUT)] != case['arms']['revised']['stdout_sha256']
            or pins[str(REF_OUTPUT)] != case['references']['1e-10']['forces_sha256']):
        raise ValueError('input identity mismatch')
    previous_energy, previous_forces = values(PRIOR_OUTPUT.read_bytes(), True)
    _, reference_forces = values(REF_OUTPUT.read_bytes(), False)
    reference_energy = case['references']['1e-10']['energy']
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    command = [str(initial.BINARY), str(initial.TOP), str(initial.CRD), '1e-5']
    started = time.monotonic()
    timed_out = False
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        child = subprocess.Popen(command, stdout=out, stderr=err, env=env,
                                 preexec_fn=initial.limit_address_space)
        while True:
            pid, status, usage = os.wait4(child.pid, os.WNOHANG)
            if pid:
                break
            if time.monotonic() - started >= initial.TIME_LIMIT:
                timed_out = True
                os.kill(child.pid, signal.SIGKILL)
                _, status, usage = os.wait4(child.pid, 0)
                break
            time.sleep(0.05)
        elapsed = time.monotonic() - started
        child.returncode = os.waitstatus_to_exitcode(status)
        out.seek(0)
        stdout = out.read()
        err.seek(0)
        stderr = err.read().decode('utf-8', errors='replace')
    result = {'exit_code': child.returncode, 'timed_out': timed_out,
              'wall_seconds': elapsed, 'peak_rss_kib': usage.ru_maxrss,
              'stdout_sha256': hashlib.sha256(stdout).hexdigest(), 'stderr': stderr}
    failure = None
    try:
        if child.returncode != 0 or timed_out:
            raise ValueError('diagnostic failed or timed out')
        energy, forces = values(stdout, True)
        deltas = [abs(a - b) for row_a, row_b in zip(forces, previous_forces)
                  for a, b in zip(row_a, row_b)]
        ref_deltas = [(abs(a - b), 0.01 + 1e-4 * abs(b))
                      for row_a, row_b in zip(forces, reference_forces)
                      for a, b in zip(row_a, row_b)]
        result.update({'energy_difference_kj_mol': abs(energy - previous_energy),
                       'max_force_difference_kj_mol_nm': max(deltas),
                       'reference_energy_difference_kj_mol': abs(energy - reference_energy),
                       'reference_energy_limit_kj_mol': 0.01 + 1e-5 * abs(reference_energy),
                       'reference_max_force_difference_kj_mol_nm': max(d for d, _ in ref_deltas),
                       'reference_force_components_over_limit': sum(d > limit for d, limit in ref_deltas)})
        if any(initial.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('a pinned input changed during the probe')
    except (ValueError, UnicodeDecodeError, IndexError) as exc:
        failure = {'type': type(exc).__name__, 'message': str(exc)}
    passed = (failure is None and result['wall_seconds'] < initial.TIME_LIMIT
              and result['peak_rss_kib'] < initial.RSS_LIMIT_KIB
              and 'kmax 43' in stderr and result['energy_difference_kj_mol'] <= 1e-7
              and result['max_force_difference_kj_mol_nm'] <= 1e-8
              and result['reference_energy_difference_kj_mol'] <= result['reference_energy_limit_kj_mol']
              and result['reference_force_components_over_limit'] == 0)
    report = {'schema_version': 1, 'status': 'passed' if passed else 'failed',
              'failure': failure, 'command': command, 'input_sha256': pins, 'result': result,
              'limitations': 'One follow-up on the same host and input; the initial hash failure remains.'}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps(report, indent=2))
    if not passed:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
