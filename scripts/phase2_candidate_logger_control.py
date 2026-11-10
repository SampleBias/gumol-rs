#!/usr/bin/env python3
"""Check the momentum logger against the isolated ordered-constraint control."""
import argparse
import math
import os
from pathlib import Path
import subprocess
import time

import phase2

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/momentum-logger-candidate-protocol-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--probe', type=Path, required=True)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--attempt', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    probe, binary, attempt, fixture, output = (p.resolve() for p in
        (args.probe, args.binary, args.attempt, args.fixture, args.output))
    reference = phase2.load_json((probe / 'manifest.json').read_text())
    if reference['status'] != 'probe_completed' or not all(reference['byte_identical_between_candidates'].values()):
        raise ValueError('expected completed byte-identical candidate controls')
    if reference['source_sha256'].get(str(binary)) != phase2.sha(binary):
        raise ValueError('candidate executable differs')
    for name in ('tip3p.prmtop', 'tip3p.inpcrd'):
        if reference['source_sha256'].get(str(fixture / name)) != phase2.sha(fixture / name):
            raise ValueError('fixture differs')
    settings = attempt / '1fs-control/settings.json'
    if reference['source_sha256'].get(str(settings)) != phase2.sha(settings):
        raise ValueError('settings differ')
    baseline = probe / 'candidate-1'
    for name, digest in reference['runs'][0]['sha256'].items():
        if phase2.sha(baseline / name) != digest:
            raise ValueError('candidate control differs')
    output.mkdir(parents=True, exist_ok=False)
    pins = phase2.snapshot_sources([Path(__file__).resolve(), ROOT / 'scripts/phase2.py', PROTOCOL,
                                   binary, settings, probe / 'manifest.json'], output)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins,
              'interpretation': phase2.load_json(PROTOCOL.read_text())['interpretation']}
    try:
        command = [str(binary), str(fixture / 'tip3p.prmtop'), str(fixture / 'tip3p.inpcrd'),
                   str(settings), str(output), '--momentum']
        started = time.monotonic()
        with (output / 'stdout.txt').open('x') as stdout, (output / 'stderr.txt').open('x') as stderr:
            result = subprocess.run(command, stdout=stdout, stderr=stderr, timeout=600,
                                    env={**os.environ, 'RAYON_NUM_THREADS': '1'}, check=False)
        report.update(command=command, exit_code=result.returncode, elapsed_seconds=time.monotonic()-started)
        if result.returncode:
            raise RuntimeError('candidate logger run failed; see retained stderr')
        report['history'] = phase2.verify_history(output / 'constraints.jsonl', 1000)
        if report['history']['constraint_count'] != 342:
            raise ValueError('constraint count differs')
        rows = [phase2.load_json(line) for line in (output / 'momentum.jsonl').read_text().splitlines()]
        if [row['step'] for row in rows] != list(range(0, 1001, 50)):
            raise ValueError('momentum rows are incomplete')
        if any(not math.isfinite(row['translation_kinetic_kj_mol']) or row['translation_kinetic_kj_mol'] < 0 for row in rows):
            raise ValueError('invalid translation kinetic energy')
        report['momentum_sha256'] = phase2.sha(output / 'momentum.jsonl')
        report['byte_identical_to_uninstrumented'] = {name: phase2.sha(output / name) == phase2.sha(baseline / name)
            for name in ('samples.jsonl', 'constraints.jsonl', 'capture.json')}
        if any(phase2.sha(p) != digest for p, digest in pins.items()):
            raise ValueError('pinned input changed during the run')
        report['status'] = 'control_completed' if all(report['byte_identical_to_uninstrumented'].values()) else 'byte_comparison_failed'
    except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'control_completed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
