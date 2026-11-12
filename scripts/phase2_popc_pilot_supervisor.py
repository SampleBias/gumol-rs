#!/usr/bin/env python3
"""Wait for the bounded POPC acquisition, then run its frozen assessment."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import phase2

ROOT = phase2.ROOT
DATA = ROOT/'dev_archive/generated/phase2-zenodo-popc-reference-20261111'
PROTOCOL = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/published-popc-same-state-pilot-protocol-v1.json'
ASSESSOR = ROOT/'scripts/phase2_popc_same_state_pilot.py'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--acquisition', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--assessment', required=True, type=Path)
    args = parser.parse_args()
    acquisition = args.acquisition.resolve()
    output = args.output.resolve()
    assessment = args.assessment.resolve()
    if assessment.exists():
        raise ValueError('assessment output already exists')
    output.mkdir(parents=True, exist_ok=False)
    pins = phase2.snapshot_sources([Path(__file__).resolve(), ROOT/'scripts/phase2.py', PROTOCOL,
                                    ASSESSOR, ROOT/'scripts/phase2_compare_popc_source_gromacs.py',
                                    ROOT/'scripts/phase2_compare_popc_short_dynamics.py'], output)
    report = {'schema_version': 1, 'status': 'failed', 'input_sha256': pins,
              'acquisition': str(acquisition), 'assessment': str(assessment)}
    started = time.monotonic()
    try:
        manifest = acquisition/'manifest.json'
        while not manifest.exists():
            if time.monotonic()-started > 10800:
                raise TimeoutError('acquisition manifest not produced within three hours')
            time.sleep(10)
        # The writer creates the manifest exclusively before flushing it.
        for attempt in range(30):
            try:
                acquired = phase2.load_json(manifest.read_text())
                break
            except (ValueError, OSError):
                if attempt == 29:
                    raise
                time.sleep(1)
        if acquired.get('status') not in ('continuation_screens_passed', 'continuation_screens_unresolved'):
            raise ValueError(f"acquisition did not complete: {acquired.get('failure', acquired.get('status'))}")
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('supervisor input changed before assessment')
        with (output/'assessment.stdout').open('x') as stdout, (output/'assessment.stderr').open('x') as stderr:
            process = subprocess.run([sys.executable, str(ASSESSOR), '--acquisition', str(acquisition),
                                      '--output', str(assessment)], stdout=stdout, stderr=stderr,
                                     env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1'),
                                     timeout=5400)
        report['assessment_exit_code'] = process.returncode
        if process.returncode:
            raise ValueError('pilot assessment failed; see retained output')
        result = phase2.load_json((assessment/'manifest.json').read_text())
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('supervisor input changed during assessment')
        report['assessment_manifest_sha256'] = phase2.sha(assessment/'manifest.json')
        report['assessment_status'] = result['status']
        report['status'] = 'supervisor_completed'
    except Exception as error:
        report['failure'] = str(error)
    report['wall_seconds'] = time.monotonic()-started
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'assessment_status',
                                                  'assessment_manifest_sha256')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
