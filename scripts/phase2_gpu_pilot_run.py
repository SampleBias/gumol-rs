#!/usr/bin/env python3
"""Run a bounded GPU POPC sample, retain failures and audit its captures."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time

import phase2_gpu_pilot_audit as audit
import phase2_gpu_pilot_energy_reference as energy_reference
import phase2_npt_segment_audit as segment_audit
import phase2


def digest(path):
    result = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            result.update(chunk)
    return result.hexdigest()


def write_new(path, value):
    with path.open('x') as stream:
        json.dump(value, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())


def execute(command, stdout, stderr, timeout):
    started = time.monotonic()
    shared_group = os.environ.get('PHASE2_GPU_SHARE_PROCESS_GROUP') == '1'
    with stdout.open('x') as out, stderr.open('x') as err:
        child = subprocess.Popen(command, stdout=out, stderr=err, start_new_session=not shared_group)
        try:
            code = child.wait(timeout=timeout)
            return {'exit_code': code, 'timed_out': False, 'wall_seconds': time.monotonic() - started,
                    'peak_child_rss_kib_cumulative': resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}
        except subprocess.TimeoutExpired:
            try:
                if shared_group:
                    child.kill()
                else:
                    os.killpg(child.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            child.wait()
            return {'exit_code': child.returncode, 'timed_out': True, 'wall_seconds': time.monotonic() - started,
                    'peak_child_rss_kib_cumulative': resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}


def main():
    started = time.monotonic()
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('topology', 'coordinates', 'frame', 'inspector', 'binary', 'bundle', 'output'):
        parser.add_argument('--' + name, required=True, type=Path)
    parser.add_argument('--expected-sha256', required=True, type=Path)
    parser.add_argument('--timeout', type=int, default=3000)
    args = parser.parse_args()
    if not 1 <= args.timeout <= 3000:
        parser.error('timeout must be between 1 and 3000 seconds')
    names = ('topology', 'coordinates', 'frame', 'inspector', 'binary', 'bundle')
    inputs = {name: getattr(args, name).resolve(strict=True) for name in names}
    if any(not path.is_file() for path in inputs.values()):
        raise ValueError('all inputs must be files')
    pins = {name: {'path': str(path), 'sha256': digest(path)} for name, path in inputs.items()}
    pins['runner'] = {'path': str(Path(__file__).resolve()), 'sha256': digest(Path(__file__).resolve())}
    pins['auditor'] = {'path': str(Path(audit.__file__).resolve()), 'sha256': digest(Path(audit.__file__).resolve())}
    pins['energy_reference'] = {'path': str(Path(energy_reference.__file__).resolve()),
                                'sha256': digest(Path(energy_reference.__file__).resolve())}
    pins['segment_auditor'] = {'path': str(Path(segment_audit.__file__).resolve()),
                               'sha256': digest(Path(segment_audit.__file__).resolve())}
    pins['segment_helper'] = {'path': str(Path(phase2.__file__).resolve()),
                              'sha256': digest(Path(phase2.__file__).resolve())}
    expected_path = args.expected_sha256.resolve(strict=True)
    expected = json.loads(expected_path.read_text())
    if not isinstance(expected, dict) or set(expected) != set(pins):
        raise ValueError('expected hashes must cover each input, runner and auditor')
    if any(expected[name] != entry['sha256'] for name, entry in pins.items()):
        raise ValueError('input differs from expected hash')
    pins['expected_sha256'] = {'path': str(expected_path), 'sha256': digest(expected_path)}
    output = args.output.resolve()
    output.mkdir(mode=0o700, parents=True, exist_ok=False)
    native = output / 'native'
    native.mkdir(mode=0o700)
    command = [str(inputs['binary']), str(inputs['topology']), str(inputs['coordinates']),
               str(inputs['frame']), '1000', 'popc', str(native), str(inputs['inspector']),
               pins['frame']['sha256'], pins['bundle']['sha256'], 'pilot']
    launch = {'schema_version': 1, 'scope': 'bounded GPU engineering sample, not acceptance',
              'inputs': pins, 'command': command, 'timeout_seconds': args.timeout,
              'thread_environment': {name: os.environ.get(name) for name in
                                     ('RAYON_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS')}}
    write_new(output / 'launch.json', launch)
    report = {'schema_version': 1, 'status': 'failed_or_incomplete'}
    try:
        remaining = args.timeout - (time.monotonic() - started)
        if remaining <= 0:
            raise ValueError('deadline expired before pilot execution')
        report['process'] = execute(command, output / 'stdout', output / 'stderr', remaining)
        if report['process']['exit_code'] != 0 or report['process']['timed_out']:
            raise ValueError('GPU pilot process failed or timed out')
        for item in pins.values():
            if digest(Path(item['path'])) != item['sha256']:
                raise ValueError('a pinned input changed during execution')
        report['audit'] = audit.audit(native)
        manifest = json.loads((native / 'manifest.json').read_text())
        segment_keys = ('schema_version', 'input_sha256', 'input_bundle_sha256',
                        'inspector_sha256', 'timestep_fs', 'segments', 'frame_interval_steps',
                        'pressure_interval_steps')
        segment_manifest = native / 'segment-manifest.json'
        write_new(segment_manifest, {key: manifest[key] for key in segment_keys})
        report['segment_audit'] = segment_audit.audit(segment_manifest, inputs['inspector'], True, True)
        report['replay_inspections'] = []
        expected_structure = report['segment_audit']['segments'][0]['structure_sha256']
        expected_targets = report['segment_audit']['segments'][0]['constraint_targets_sha256']
        for name in ('continuation-replay-checkpoint', 'replay-checkpoint'):
            remaining = args.timeout - (time.monotonic() - started)
            if remaining <= 0:
                raise ValueError('deadline expired before replay checkpoint inspection')
            out = output / f'{name}-inspection.json'
            result = execute([str(inputs['inspector']), str(native / f'{name}.json')], out,
                             output / f'{name}-inspection.stderr', min(60, remaining))
            if result['exit_code'] != 0 or result['timed_out']:
                raise ValueError(f'checkpoint inspection failed: {name}')
            state = json.loads(out.read_text())
            if (state.get('schema_version') != 1 or state.get('step') != 508
                    or state.get('barostat_steps') != 508 or state.get('atoms') != 32512
                    or state.get('time_fs') != 508.0
                    or state.get('input_sha256') != pins['frame']['sha256']
                    or state.get('input_bundle_sha256') != pins['bundle']['sha256']
                    or state.get('structure_sha256') != expected_structure
                    or state.get('constraint_targets_sha256') != expected_targets):
                raise ValueError(f'checkpoint inspection metadata differs: {name}')
            report['replay_inspections'].append(state)
        remaining = args.timeout - (time.monotonic() - started)
        if remaining <= 0:
            raise ValueError('deadline expired before independent energy comparison')
        reference_path = output / 'energy-reference.json'
        reference_command = [sys.executable, pins['energy_reference']['path'],
                             '--topology', str(inputs['topology']), '--pilot', str(native),
                             '--output', str(reference_path)]
        report['energy_process'] = execute(reference_command, output / 'energy-stdout',
                                           output / 'energy-stderr', remaining)
        if report['energy_process']['exit_code'] != 0 or report['energy_process']['timed_out']:
            raise ValueError('independent energy comparison failed or timed out')
        report['energy_reference'] = json.loads(reference_path.read_text())
        if report['energy_reference'].get('status') != 'independent_energy_checks_passed':
            raise ValueError('independent energy comparison did not pass')
        for item in pins.values():
            if digest(Path(item['path'])) != item['sha256']:
                raise ValueError('a pinned input changed during reference comparison')
        report['status'] = 'provisional_capture_and_energy_checks_passed'
    except Exception as error:
        report['failure'] = f'{type(error).__name__}: {error}'
    report['outputs_sha256'] = {str(p.relative_to(output)): digest(p)
                                for p in sorted(output.rglob('*')) if p.is_file()}
    write_new(output / 'result.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] != 'provisional_capture_and_energy_checks_passed')


if __name__ == '__main__':
    sys.exit(main())
