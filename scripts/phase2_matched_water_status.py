#!/usr/bin/env python3
"""Show progress of the bounded matched-COM water investigation."""
import argparse
import json
from pathlib import Path

import phase2

DEFAULT = phase2.ROOT/'dev_archive/generated/phase2-recovery-20261110/matched-water-ensemble-long-v1'


def last_step(path):
    if not path.exists():
        return None
    with path.open('rb') as stream:
        size = stream.seek(0, 2)
        stream.seek(max(0, size-16384))
        lines = stream.read().splitlines()
    for line in reversed(lines):
        try:
            row = json.loads(line)
        except (ValueError, UnicodeDecodeError):
            continue
        if isinstance(row, dict) and isinstance(row.get('step'), int):
            return row['step']
        if isinstance(row, dict) and row.get('kind') == 'end':
            return row.get('final_step')
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=DEFAULT)
    args = parser.parse_args()
    output = args.output.resolve()
    launch = output/'launch.json'
    if not launch.exists():
        raise FileNotFoundError(f'no investigation launch record: {launch}')
    final = output/'manifest.json'
    report = {'status': phase2.load_json(final.read_text())['status'] if final.exists()
              else 'running_or_interrupted', 'cases': []}
    for dt in (1, 2):
        for replica in (1, 2, 3):
            directory = output/f'{dt}fs-{replica}'
            result = directory/'result.json'
            if result.exists():
                value = phase2.load_json(result.read_text())
                case = {'timestep_fs': dt, 'replica': replica, 'stage': value['status']}
            elif not directory.exists():
                case = {'timestep_fs': dt, 'replica': replica, 'stage': 'queued'}
            else:
                ref = last_step(directory/'reference-progress.jsonl')
                native = last_step(directory/'pressure/constraints.jsonl')
                target = 450000//dt
                case = {'timestep_fs': dt, 'replica': replica,
                        'stage': 'reference' if ref is not None else 'native',
                        'last_recorded_step': ref if ref is not None else native,
                        'target_steps': target}
            report['cases'].append(case)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
