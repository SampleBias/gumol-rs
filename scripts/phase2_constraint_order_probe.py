#!/usr/bin/env python3
"""Run the prespecified isolated constraint-order hypothesis probe."""
import argparse
import os
from pathlib import Path
import subprocess
import time

import phase2
from phase2_momentum_replay import sample_difference

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/momentum-constraint-order-protocol-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True, help='isolated candidate source tree')
    parser.add_argument('--attempt', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    source, attempt, fixture, output = (p.resolve() for p in
                                        (args.source, args.attempt, args.fixture, args.output))
    if source == ROOT.resolve():
        raise ValueError('the candidate must be in an isolated source tree')
    binary = source / 'target/release/examples/phase2_ensemble'
    original = (ROOT / 'gumol-sim/src/md/constraints.rs').read_text()
    before = 'let light_bonds: Vec<Bond> = bonds'
    after = 'let mut light_bonds: Vec<Bond> = bonds'
    boundary = '            .collect();\n        if size == 3 && bonds.len() == 2 && light_bonds.len() == 2 {'
    sorted_boundary = '            .collect();\n        light_bonds.sort_by_key(|bond| (bond.i(), bond.j()));\n        if size == 3 && bonds.len() == 2 && light_bonds.len() == 2 {'
    if original.count(before) != 1 or original.count(boundary) != 1:
        raise ValueError('original constraint source does not match the prospective patch')
    expected = original.replace(before, after, 1).replace(boundary, sorted_boundary, 1)
    if (source / 'gumol-sim/src/md/constraints.rs').read_text() != expected:
        raise ValueError('candidate constraint source differs from the prospective patch')
    if (source / 'examples/phase2_ensemble.rs').read_bytes() != (ROOT / 'examples/phase2_ensemble.rs').read_bytes():
        raise ValueError('candidate diagnostic source differs from the local example')
    previous = phase2.load_json((attempt / 'manifest.json').read_text())
    baseline = attempt / '1fs-control'
    if previous['status'] != 'failed_or_incomplete' or previous['cases'][2]['status'] != 'completed':
        raise ValueError('expected the retained failed instrumentation attempt')
    for name in ('tip3p.prmtop', 'tip3p.inpcrd'):
        path = fixture / name
        if previous['source_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError('fixture differs from original control')
    for name, digest in previous['cases'][2]['sha256'].items():
        if phase2.sha(baseline / name) != digest:
            raise ValueError('original control output differs from manifest')
    output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_momentum_replay.py', PROTOCOL,
             source / 'gumol-sim/src/md/constraints.rs', source / 'examples/phase2_ensemble.rs',
             source / 'Cargo.lock', binary, fixture / 'tip3p.prmtop', fixture / 'tip3p.inpcrd',
             baseline / 'settings.json', attempt / 'manifest.json']
    pins = phase2.snapshot_sources(files, output)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins, 'runs': [],
              'interpretation': phase2.load_json(PROTOCOL.read_text())['interpretation']}
    try:
        for index in (1, 2):
            directory = output / f'candidate-{index}'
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
                raise RuntimeError(f'candidate {index} failed; see retained stderr')
            entry['history'] = phase2.verify_history(directory / 'constraints.jsonl', 1000)
            entry['sample_max_absolute_difference_from_original'] = sample_difference(directory / 'samples.jsonl', baseline / 'samples.jsonl')
            entry['sha256'] = {name: phase2.sha(directory / name) for name in
                               ('samples.jsonl', 'constraints.jsonl', 'capture.json')}
        report['byte_identical_between_candidates'] = {name: report['runs'][0]['sha256'][name] == report['runs'][1]['sha256'][name]
            for name in ('samples.jsonl', 'constraints.jsonl', 'capture.json')}
        if any(phase2.sha(p) != pins[str(p)] for p in files):
            raise ValueError('pinned source or input changed during probe')
        report['status'] = 'probe_completed'
    except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'probe_completed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
