#!/usr/bin/env python3
"""Resume the Phase 2 handoff after the recorded CMake PATH failure."""
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time

import phase2
import phase2_npt_membrane_pilot as pilot
import phase2_recovered_water_handoff_v3 as recovered
import phase2_water_to_membrane as handoff

ROOT, RECOVERY = pilot.ROOT, pilot.RECOVERY
FAILED = RECOVERY/'water-to-membrane-recovery-handoff-v3'
OUTPUT = RECOVERY/'water-to-membrane-build-retry-v1'
ASSESSMENT = ROOT/'scripts/phase2_membrane_pilot_assessment.py'
ADAPTER = ROOT/'scripts/phase2_recovered_water_handoff_v3.py'


def execute(command, name, timeout, env):
    with (OUTPUT/f'{name}.stdout').open('x') as stdout, (OUTPUT/f'{name}.stderr').open('x') as stderr:
        proc = subprocess.Popen([str(x) for x in command], cwd=ROOT, env=env,
                                stdout=stdout, stderr=stderr, start_new_session=True)
        try:
            code = proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            raise TimeoutError(f'{name} exceeded its wall limit')
    if code:
        raise RuntimeError(f'{name} failed with exit code {code}; see logs')


def main():
    pilot.WATER, pilot.FINAL_REPORT = recovered.recovery.RUN, recovered.recovery.REPORT
    failed = phase2.load_json((FAILED/'status.json').read_text())
    stderr = (FAILED/'sim.stderr').read_text()
    if (failed.get('status') != 'stopped' or failed.get('failure') != 'sim failed with exit code 101; see logs'
            or 'failed to execute command: No such file or directory' not in stderr
            or 'is `cmake` not installed?' not in stderr):
        raise ValueError('prior handoff failure does not match the recorded CMake environment failure')
    if not handoff.check_water():
        raise ValueError('water assessment is not available')
    pilot.check_integrated_source()
    cmake = shutil.which('cmake')
    if not cmake or not shutil.which('cargo') or not shutil.which('cc'):
        raise ValueError('CMake, Cargo and the C compiler must be available')
    OUTPUT.mkdir(parents=True, exist_ok=False)
    pins = {str(path): phase2.sha(path) for path in [Path(__file__).resolve(), ASSESSMENT, ADAPTER,
            ROOT/'scripts/phase2_npt_membrane_pilot.py', ROOT/'scripts/phase2_npt_segment_audit.py',
            ROOT/'scripts/phase2_walp_structure.py', ROOT/'scripts/phase2_membrane_structure_series.py',
            ROOT/'scripts/phase2_membrane_structure_diagnostic.py', ROOT/'scripts/phase2_fresh_membrane_pressure.py',
            ROOT/'scripts/phase2_matched_water_recovery_v3.py', ROOT/'scripts/phase2_water_to_membrane.py',
            ROOT/'scripts/phase2.py', pilot.PROTOCOL]}
    started = time.monotonic()
    report = {'schema_version': 1, 'status': 'running', 'stage': 'preflight',
              'prior_failure_status_sha256': phase2.sha(FAILED/'status.json'),
              'prior_failure_log_sha256': phase2.sha(FAILED/'sim.stderr'),
              'water_manifest_sha256': phase2.sha(pilot.WATER/'manifest.json'),
              'cmake': cmake, 'input_sha256': pins, 'events': []}
    env = dict(os.environ, CMAKE=cmake, CARGO_NET_OFFLINE='true', CARGO_BUILD_JOBS='2',
               CARGO_TARGET_DIR=str(FAILED/'cargo-target'))

    def record(stage):
        report['stage'] = stage
        report['events'].append({'stage': stage, 'elapsed_seconds': time.monotonic()-started})
        temp = OUTPUT/'status.tmp'
        temp.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
        os.replace(temp, OUTPUT/'status.json')

    def verify():
        if any(not Path(path).is_file() or phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('retry source or pilot protocol changed')
        if not handoff.check_water() or phase2.sha(pilot.WATER/'manifest.json') != report['water_manifest_sha256']:
            raise ValueError('water assessment changed')
        pilot.check_integrated_source()

    try:
        record('preflight')
        checks = [
            ('format', ['cargo', 'fmt', '--check'], 1800),
            ('sim', ['cargo', 'test', '--locked', '--offline', '-p', 'gumol-sim', '--lib', '--release'], 7200),
            ('input', ['cargo', 'test', '--locked', '--offline', '-p', 'gumol-input', '--release'], 7200),
            ('cli', ['cargo', 'test', '--locked', '--offline', '-p', 'gumol', '--test', 'agent-cli', '--release'], 7200),
            ('clippy', ['cargo', 'clippy', '--locked', '--offline', '--workspace', '--exclude', 'gumol-gpu', '--lib', '--bins'], 7200),
            ('integration', ['cargo', 'test', '--locked', '--offline', '-p', 'gumol', '--tests', '--release'], 14400),
        ]
        for name, command, timeout in checks:
            verify()
            record('test_'+name)
            execute(command, name, timeout, env)
        verify()
        record('membrane_pilots')
        execute([sys.executable, ADAPTER, 'pilot', '--output', OUTPUT/'membrane-pilots'], 'pilots', 46000, env)
        manifest = phase2.load_json((OUTPUT/'membrane-pilots/manifest.json').read_text())
        if manifest.get('status') != 'bounded_engineering_pilots_completed_equilibration_open':
            raise ValueError('pilot manifest does not record completed engineering pilots')
        verify()
        record('pilot_assessment')
        execute([sys.executable, ASSESSMENT, '--pilot', OUTPUT/'membrane-pilots', '--output',
                 OUTPUT/'pilot-assessment'], 'assessment', 1200, env)
        result = phase2.load_json((OUTPUT/'pilot-assessment/manifest.json').read_text())
        if result.get('status') != 'engineering_pilot_assessment_completed_equilibration_open':
            raise ValueError('pilot assessment did not complete')
        report['status'] = 'pilot_assessment_completed_equilibration_open'
        record('complete')
        return 0
    except Exception as error:
        report.update(status='stopped', failure=str(error))
        record('stopped')
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
