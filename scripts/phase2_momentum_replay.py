#!/usr/bin/env python3
"""Repeat the uninstrumented control to investigate byte reproducibility."""
import argparse
import math
import os
from pathlib import Path
import subprocess
import time

import phase2

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/momentum-replay-protocol-v1.json'


def sample_difference(left, right):
    a = [phase2.load_json(line) for line in left.read_text().splitlines()]
    b = [phase2.load_json(line) for line in right.read_text().splitlines()]
    if len(a) != len(b) or not a or any(set(x) != set(y) for x, y in zip(a, b)):
        raise ValueError('sample shapes differ')
    differences = {}
    for key in a[0]:
        values = [abs(x[key] - y[key]) for x, y in zip(a, b)]
        if not all(math.isfinite(v) for v in values):
            raise ValueError('non-finite sample difference')
        differences[key] = max(values)
    return differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--attempt', type=Path, required=True)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    attempt, binary, fixture, output = (p.resolve() for p in
                                        (args.attempt, args.binary, args.fixture, args.output))
    previous = phase2.load_json((attempt / 'manifest.json').read_text())
    if previous['status'] != 'failed_or_incomplete' or previous['cases'][2]['status'] != 'completed':
        raise ValueError('expected retained failed instrumentation check with completed control')
    baseline = attempt / '1fs-control'
    original = previous['source_sha256']
    for path in (binary, fixture / 'tip3p.prmtop', fixture / 'tip3p.inpcrd'):
        if original.get(str(path)) != phase2.sha(path):
            raise ValueError(f'original executable or fixture differs: {path}')
    for name, digest in previous['cases'][2]['sha256'].items():
        if phase2.sha(baseline / name) != digest:
            raise ValueError(f'original control output differs: {name}')
    output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', PROTOCOL, binary, fixture / 'tip3p.prmtop',
             fixture / 'tip3p.inpcrd', baseline / 'settings.json', attempt / 'manifest.json']
    pins = phase2.snapshot_sources(files, output)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins, 'runs': [],
              'interpretation': phase2.load_json(PROTOCOL.read_text())['interpretation']}
    try:
        for index in (1, 2):
            directory = output / f'control-{index}'
            directory.mkdir()
            command = [str(binary), str(fixture / 'tip3p.prmtop'), str(fixture / 'tip3p.inpcrd'),
                       str(baseline / 'settings.json'), str(directory)]
            started = time.monotonic()
            with (directory / 'stdout.txt').open('x') as stdout, (directory / 'stderr.txt').open('x') as stderr:
                result = subprocess.run(command, stdout=stdout, stderr=stderr, timeout=600,
                                        env={**os.environ, 'RAYON_NUM_THREADS': '1'}, check=False)
            entry = {'command': command, 'exit_code': result.returncode, 'elapsed_seconds': time.monotonic()-started}
            report['runs'].append(entry)
            if result.returncode:
                raise RuntimeError(f'control {index} failed; see retained stderr')
            entry['history'] = phase2.verify_history(directory / 'constraints.jsonl', 1000)
            entry['byte_identical_to_original'] = {name: phase2.sha(directory / name) == phase2.sha(baseline / name)
                for name in ('samples.jsonl', 'constraints.jsonl', 'capture.json')}
            entry['sample_max_absolute_difference'] = sample_difference(directory / 'samples.jsonl', baseline / 'samples.jsonl')
        if any(phase2.sha(p) != pins[str(p)] for p in files):
            raise ValueError('pinned input changed during replay')
        report['status'] = 'replay_completed'
    except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'replay_completed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
