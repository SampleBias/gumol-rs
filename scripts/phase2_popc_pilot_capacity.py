#!/usr/bin/env python3
"""Choose a bounded local thread count for the fixed-cell POPC pilot."""
import argparse
import json
import os
from pathlib import Path
import resource
import subprocess
import time

import numpy as np
import phase2
from phase2_compare_popc_short_dynamics import AMBER_TOPOLOGY, DATA, comparison
from phase2_popc_continuation import NATIVE

ROOT = phase2.ROOT
PROTOCOL = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/published-popc-same-state-pilot-protocol-v1.json'
PRIOR = DATA/'continuation-100-step-100ns-recovery-v1'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    old_manifest = PRIOR/'manifest.json'
    if phase2.sha(old_manifest) != protocol['prior_100_step_manifest_sha256']:
        raise ValueError('prior continuation manifest changed')
    old = phase2.load_json(old_manifest.read_text())
    old_state = PRIOR/'native/state-0.json'
    old_process = PRIOR/'native/native-process.json'
    for path in (old_state, old_process):
        if phase2.sha(path) != old['output_sha256'][str(path.relative_to(PRIOR))]:
            raise ValueError(f'prior native output changed: {path}')
    coord = DATA/'reconstructed-v1/100000/frame.inpcrd'
    if phase2.sha(coord) != old['input_sha256'][str(coord)]:
        raise ValueError('prior coordinates differ')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed'}
    try:
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                 ROOT/'scripts/phase2_compare_popc_short_dynamics.py',
                 ROOT/'examples/phase2_popc_short_dynamics.rs', ROOT/'Cargo.lock',
                 PROTOCOL, old_manifest, old_state, old_process, NATIVE, coord, AMBER_TOPOLOGY]
        pins = phase2.snapshot_sources(files, output)
        report['input_sha256'] = pins
        native = output/'native'
        native.mkdir()
        env = dict(os.environ, RAYON_NUM_THREADS='4', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        def bound():
            n = protocol['resources']['address_limit_bytes']
            resource.setrlimit(resource.RLIMIT_AS, (n, n))
        begin = time.monotonic()
        with (native/'stdout').open('x') as stdout, (native/'stderr').open('x') as stderr:
            process = subprocess.run([str(NATIVE), str(AMBER_TOPOLOGY), str(coord), str(native),
                                      str(protocol['velocity_seed']), '10'], env=env, cwd=native,
                                     stdout=stdout, stderr=stderr, timeout=300, preexec_fn=bound)
        seconds = time.monotonic()-begin
        if process.returncode:
            raise ValueError(f'four-thread worker exited {process.returncode}')
        report['geometry'] = phase2.verify_history(native/'constraints.jsonl', 10)
        a, b = (phase2.load_json(p.read_text()) for p in (native/'state-0.json', old_state))
        q, qb = (np.asarray(s['positions_nm']) for s in (a, b))
        fa, fb = (np.asarray(s['forces_kj_mol_nm']) for s in (a, b))
        if not all(np.isfinite(x).all() for x in (q, qb, fa, fb)):
            raise ValueError('nonfinite benchmark initial state')
        difference = float(np.max(np.abs(q-qb)))
        limits = protocol['force_limits']
        forces = comparison(fa, fb, limits['absolute_kj_mol_nm'], limits['relative'])
        prior_seconds = phase2.load_json(old_process.read_text())['wall_seconds']
        speedup = (prior_seconds/100)/(seconds/10)
        initial_pass = difference <= 0.0001 and forces['components_above_limit'] == 0
        report.update({'four_thread_seconds': seconds, 'prior_one_thread_100_step_seconds': prior_seconds,
                       'speedup_ratio': speedup, 'initial_position_max_abs_nm': difference,
                       'initial_force_comparison': forces, 'initial_screens_passed': initial_pass,
                       'selected_threads': 4 if initial_pass and speedup >= 1.2 else 1})
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('capacity inputs changed')
        report['status'] = 'thread_measurement_complete'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'four_thread_seconds',
          'speedup_ratio', 'initial_position_max_abs_nm', 'initial_force_comparison', 'selected_threads')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
