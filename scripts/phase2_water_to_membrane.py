#!/usr/bin/env python3
"""Continue the local Phase 2 workflow only after the final water gates pass."""
import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

import phase2
import phase2_npt_membrane_pilot as pilot


def check_water():
    water_path = pilot.WATER/'manifest.json'
    finalizer_path = pilot.WATER/'finalization-v1/manifest.json'
    if not water_path.exists() or not finalizer_path.exists():
        return False
    try:
        water = phase2.load_json(water_path.read_text())
        finalizer = phase2.load_json(finalizer_path.read_text())
    except (OSError, ValueError):
        # A writer may have created a manifest but not yet finished writing it.
        return False
    pilot.validate_water_assessment(water, finalizer, phase2.sha(water_path))
    if (finalizer.get('report') != str(pilot.FINAL_REPORT)
            or finalizer.get('report_sha256') != phase2.sha(pilot.FINAL_REPORT)):
        raise ValueError('final water assessment report differs')
    pilot.verify_water_outputs(water)
    return True


def check_pinned_inputs():
    launch = phase2.load_json((pilot.WATER/'launch.json').read_text())
    pins = launch['input_sha256']
    if not pins:
        raise ValueError('water launch input pins missing')
    for path, expected in pins.items():
        if not Path(path).is_file() or phase2.sha(path) != expected:
            raise ValueError(f'water launch input changed: {path}')
    for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
        actual = {str(p) for p in (pilot.ROOT/crate/'src').rglob('*.rs')}
        expected = {p for p in pins if p.startswith(str(pilot.ROOT/crate/'src') + os.sep)}
        if actual != expected:
            raise ValueError(f'water launch source file set changed: {crate}')


def execute(command, output, name, timeout, env):
    with (output/f'{name}.stdout').open('x') as stdout, (output/f'{name}.stderr').open('x') as stderr:
        process = subprocess.Popen(command, cwd=pilot.ROOT, env=env, stdout=stdout, stderr=stderr,
                                   start_new_session=True)
        try:
            code = process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            raise TimeoutError(f'{name} exceeded its wall limit')
    if code:
        raise RuntimeError(f'{name} failed with exit code {code}; see logs')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--wait-seconds', type=int, default=90000)
    args = parser.parse_args()
    if not 0 <= args.wait_seconds <= 90000:
        parser.error('wait must be between 0 and 90000 seconds')
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'waiting_for_water', 'stage': 'water',
              'source_sha256': phase2.sha(Path(__file__).resolve()), 'events': []}
    protocol_sha = phase2.sha(pilot.PROTOCOL)
    protocol = phase2.load_json(pilot.PROTOCOL.read_text())
    pilot.validate_settings(protocol)
    handoff_inputs = [Path(__file__).resolve(), pilot.PROTOCOL,
                      pilot.ROOT/'scripts/phase2_npt_membrane_pilot.py',
                      pilot.ROOT/'scripts/phase2_npt_segment_audit.py',
                      pilot.ROOT/'scripts/phase2_fresh_membrane_pressure.py',
                      pilot.ROOT/'scripts/phase2_membrane_structure_series.py',
                      pilot.ROOT/'scripts/phase2_membrane_structure_diagnostic.py',
                      pilot.ROOT/'scripts/phase2.py', pilot.GATE/'npt-restart-candidate-v2.patch']
    handoff_pins = {str(path): phase2.sha(path) for path in handoff_inputs}
    report['handoff_input_sha256'] = handoff_pins
    started = time.monotonic()

    def check_handoff_inputs():
        if any(not Path(path).is_file() or phase2.sha(path) != digest for path, digest in handoff_pins.items()):
            raise ValueError('handoff source or pilot input changed during wait')

    def record(stage):
        report['stage'] = stage
        report['events'].append({'stage': stage, 'elapsed_seconds': time.monotonic()-started})
        temp = output/'status.tmp'
        temp.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
        os.replace(temp, output/'status.json')

    try:
        record('water')
        while not check_water():
            if time.monotonic()-started >= args.wait_seconds:
                raise TimeoutError('water finalizer did not complete within handoff wait')
            time.sleep(min(10, max(0.01, args.wait_seconds-(time.monotonic()-started))))
        record('verify_inputs')
        check_handoff_inputs()
        check_pinned_inputs()
        patch = pilot.GATE/'npt-restart-candidate-v2.patch'
        if phase2.sha(patch) != protocol['candidate_patch_sha256']:
            raise ValueError('restart patch differs from pilot protocol')
        env = dict(os.environ, CARGO_NET_OFFLINE='true', CARGO_TARGET_DIR=str(output/'cargo-target'))
        execute(['git', 'apply', '--check', str(patch)], output, 'patch-check', 60, env)
        record('integrate_restart')
        execute(['git', 'apply', str(patch)], output, 'patch', 60, env)
        pilot.check_integrated_source()
        report['status'] = 'running'
        checks = [
            ('format', ['cargo', 'fmt', '--check'], 1800),
            ('sim', ['cargo', 'test', '--locked', '--offline', '-p', 'gumol-sim', '--lib', '--release'], 7200),
            ('input', ['cargo', 'test', '--locked', '--offline', '-p', 'gumol-input', '--release'], 7200),
            ('cli', ['cargo', 'test', '--locked', '--offline', '-p', 'gumol', '--test', 'agent-cli', '--release'], 7200),
            ('clippy', ['cargo', 'clippy', '--locked', '--offline', '--workspace', '--exclude', 'gumol-gpu', '--lib', '--bins'], 7200),
            ('integration', ['cargo', 'test', '--locked', '--offline', '-p', 'gumol', '--tests', '--release'], 14400),
        ]
        for name, command, timeout in checks:
            record('test_'+name)
            execute(command, output, name, timeout, env)
            pilot.check_integrated_source()
        check_handoff_inputs()
        if not check_water() or phase2.sha(pilot.PROTOCOL) != protocol_sha:
            raise ValueError('water or pilot protocol changed before pilot')
        record('membrane_pilots')
        execute([sys.executable, str(pilot.ROOT/'scripts/phase2_npt_membrane_pilot.py'), '--output',
                 str(output/'membrane-pilots')], output, 'pilots', 46000, env)
        result = phase2.load_json((output/'membrane-pilots/manifest.json').read_text())
        if result.get('status') != 'bounded_engineering_pilots_completed_equilibration_open':
            raise ValueError('pilot manifest does not record completed engineering pilots')
        report['status'] = 'pilots_completed_equilibration_open'
        record('complete')
    except Exception as error:
        report.update(status='stopped', failure=str(error))
        record('stopped')
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
