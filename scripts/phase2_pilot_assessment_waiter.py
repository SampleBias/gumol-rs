#!/usr/bin/env python3
"""Run the pilot assessment after the recovered-water handoff succeeds."""
import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

import phase2
from phase2_fresh_membrane_pressure import RECOVERY, ROOT

HANDOFF = RECOVERY/'water-to-membrane-recovery-handoff-v2'
ASSESSMENT = ROOT/'scripts/phase2_membrane_pilot_assessment.py'
OUTPUT = RECOVERY/'membrane-pilot-assessment-v1'
LOGS = RECOVERY/'membrane-pilot-assessment-waiter-v1'


def classify(status):
    state = status.get('status')
    if state in ('waiting_for_water', 'running'):
        return 'waiting'
    if state == 'pilots_completed_equilibration_open' and status.get('stage') == 'complete':
        return 'ready'
    if state == 'stopped':
        raise ValueError(f"handoff stopped: {status.get('failure', 'unknown reason')}")
    raise ValueError(f'unrecognized handoff status: {state}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wait-seconds', type=int, default=172800)
    args = parser.parse_args()
    if not 0 <= args.wait_seconds <= 172800:
        parser.error('wait must be between 0 and 172800 seconds')
    files = [Path(__file__).resolve(), ASSESSMENT, ROOT/'scripts/phase2_walp_structure.py',
             ROOT/'scripts/phase2_npt_membrane_pilot.py', ROOT/'scripts/phase2_npt_segment_audit.py',
             ROOT/'scripts/phase2_membrane_structure_diagnostic.py',
             ROOT/'scripts/phase2_membrane_structure_series.py', ROOT/'scripts/phase2_fresh_membrane_pressure.py',
             ROOT/'scripts/phase2.py']
    pins = {str(p): phase2.sha(p) for p in files}
    LOGS.mkdir(parents=True, exist_ok=False)
    report = {'status': 'waiting_for_handoff', 'input_sha256': pins}
    started = time.monotonic()

    def record():
        temp = LOGS/'status.tmp'
        temp.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
        os.replace(temp, LOGS/'status.json')

    try:
        record()
        while True:
            path = HANDOFF/'status.json'
            if path.is_file():
                status = phase2.load_json(path.read_text())
                if classify(status) == 'ready':
                    break
            if time.monotonic()-started >= args.wait_seconds:
                raise TimeoutError('handoff did not complete within the assessment wait')
            time.sleep(min(10, max(.01, args.wait_seconds-(time.monotonic()-started))))
        if any(not Path(p).is_file() or phase2.sha(p) != digest for p, digest in pins.items()):
            raise ValueError('assessment source changed while waiting')
        report['status'] = 'running_assessment'
        report['handoff_status_sha256'] = phase2.sha(path)
        record()
        with (LOGS/'assessment.stdout').open('x') as stdout, (LOGS/'assessment.stderr').open('x') as stderr:
            proc = subprocess.Popen([sys.executable, str(ASSESSMENT), '--pilot', str(HANDOFF/'membrane-pilots'),
                                     '--output', str(OUTPUT)], stdout=stdout, stderr=stderr, start_new_session=True)
            try:
                code = proc.wait(timeout=1200)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
                raise TimeoutError('assessment exceeded its wall limit')
        if code:
            raise ValueError(f'assessment exited {code}; see assessment logs')
        result_path = OUTPUT/'manifest.json'
        result = phase2.load_json(result_path.read_text())
        if result.get('status') != 'engineering_pilot_assessment_completed_equilibration_open':
            raise ValueError('assessment manifest does not record completion')
        if any(not Path(p).is_file() or phase2.sha(p) != digest for p, digest in pins.items()):
            raise ValueError('assessment source changed during execution')
        report.update(status='assessment_completed_equilibration_open',
                      assessment_manifest_sha256=phase2.sha(result_path))
        record()
        return 0
    except Exception as error:
        report.update(status='stopped', failure=str(error))
        record()
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
