#!/usr/bin/env python3
"""Audit new-file constraint histories and checked NPT checkpoint boundaries."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import struct

import phase2


def digest(value):
    if not isinstance(value, str) or re.fullmatch(r'[0-9a-f]{64}', value) is None:
        raise ValueError('expected a lowercase SHA-256 digest')
    return value


def target_digest(targets):
    result = hashlib.sha256(b'gumol-constrained-targets-v1\0')
    for first, second, distance in targets:
        result.update(struct.pack('<QQd', first, second, distance))
    return result.hexdigest()


def read_artifact(root, spec, used):
    if not isinstance(spec, dict) or set(spec) != {'path', 'sha256'}:
        raise ValueError('artifact must contain only path and sha256')
    path = Path(spec['path'])
    if path.is_absolute() or '..' in path.parts or not path.parts:
        raise ValueError('artifact paths must be relative to the manifest directory')
    path = (root/path).resolve(strict=True)
    try:
        path.relative_to(root)
    except ValueError as error:
        raise ValueError('artifact path escapes the manifest directory') from error
    if not path.is_file():
        raise ValueError('artifact paths must be unique regular files')
    stat = path.stat()
    identity = (stat.st_dev, stat.st_ino)
    if path in used or identity in used:
        raise ValueError('artifact paths must be unique regular files')
    used.add(path)
    used.add(identity)
    expected = digest(spec['sha256'])
    if phase2.sha(path) != expected:
        raise ValueError(f'artifact hash differs: {spec["path"]}')
    return path


def frame_boundary(path, start, end, atoms, timestep_fs, cadence):
    expected = [start] + list(range((start//cadence+1)*cadence, end+1, cadence))
    if expected[-1] != end:
        expected.append(end)
    first = last = None
    count = 0
    with path.open() as stream:
        for index, line in enumerate(stream):
            frame = phase2.load_json(line)
            if index >= len(expected) or not isinstance(frame, dict) or set(frame) != {
                    'step', 'time_ps', 'temperature_k', 'positions_nm', 'velocities_nm_ps', 'box_nm'}:
                raise ValueError('invalid structural-frame record')
            if type(frame['step']) is not int or frame['step'] != expected[index]:
                raise ValueError('structural-frame cadence or endpoints differ')
            for key in ('time_ps', 'temperature_k'):
                value = frame[key]
                if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                    raise ValueError('invalid structural-frame scalar')
            if frame['temperature_k'] <= 0 or not math.isclose(frame['time_ps']*1000, expected[index]*timestep_fs,
                                                               rel_tol=1e-12, abs_tol=1e-9):
                raise ValueError('structural-frame time or temperature differs')
            for key, length in (('positions_nm', atoms), ('velocities_nm_ps', atoms)):
                rows = frame[key]
                if not isinstance(rows, list) or len(rows) != length:
                    raise ValueError('structural-frame atom count differs')
                for row in rows:
                    if (not isinstance(row, list) or len(row) != 3 or any(isinstance(x, bool)
                            or not isinstance(x, (int, float)) or not math.isfinite(x) for x in row)):
                        raise ValueError('invalid structural-frame coordinates or velocities')
            box = frame['box_nm']
            if (not isinstance(box, list) or len(box) != 3 or any(isinstance(x, bool)
                    or not isinstance(x, (int, float)) or not math.isfinite(x) or x <= 0 for x in box)):
                raise ValueError('invalid structural-frame cell')
            canonical = json.dumps(frame, sort_keys=True, separators=(',', ':'), allow_nan=False)
            if first is None:
                first = canonical
            last = canonical
            count += 1
    if count != len(expected):
        raise ValueError('structural-frame series is incomplete')
    return first, last


def verify_trials(path, start, end, interval):
    expected = range((start//interval+1)*interval, end+1, interval)
    count = accepted = 0
    keys = {'step', 'accepted', 'acceptance_uniform', 'old_volume_nm3', 'proposed_volume_nm3',
            'length_scale', 'energy_change_kj_mol', 'cost'}
    with path.open() as stream:
        for line in stream:
            trial = phase2.load_json(line)
            if not isinstance(trial, dict) or set(trial) != keys or count >= len(expected):
                raise ValueError('invalid or excessive pressure-trial record')
            if type(trial['step']) is not int or trial['step'] != expected[count] or type(trial['accepted']) is not bool:
                raise ValueError('pressure-trial schedule or decision differs')
            for key in ('acceptance_uniform', 'old_volume_nm3', 'proposed_volume_nm3'):
                value = trial[key]
                if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                    raise ValueError('invalid pressure-trial scalar')
            if not 0 <= trial['acceptance_uniform'] < 1 or trial['old_volume_nm3'] <= 0:
                raise ValueError('invalid pressure-trial uniform or initial volume')
            scale = trial['length_scale']
            if (not isinstance(scale, list) or len(scale) != 3 or any(isinstance(x, bool)
                    or not isinstance(x, (int, float)) or not math.isfinite(x) or x <= 0 for x in scale)):
                raise ValueError('invalid pressure-trial scale')
            cost, energy = trial['cost'], trial['energy_change_kj_mol']
            if cost is None or energy is None:
                if cost is not None or energy is not None or trial['accepted']:
                    raise ValueError('invalid pressure-trial rejection record')
            else:
                if any(isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x)
                       for x in (cost, energy)) or trial['proposed_volume_nm3'] <= 0:
                    raise ValueError('invalid pressure-trial energy or cost')
                expected_accept = cost <= 0 or trial['acceptance_uniform'] < math.exp(-cost)
                if trial['accepted'] != expected_accept:
                    raise ValueError('pressure-trial Metropolis decision differs')
            count += 1
            accepted += int(trial['accepted'])
    if count != len(expected):
        raise ValueError('pressure-trial series is incomplete')
    return {'trials': count, 'accepted': accepted}


def audit(manifest_path, inspector, require_frames=False, require_trials=False):
    manifest_path, inspector = manifest_path.resolve(strict=True), inspector.resolve(strict=True)
    root = manifest_path.parent
    auditor_path = Path(__file__).resolve()
    helper_path = Path(phase2.__file__).resolve()
    manifest_hash, inspector_hash, auditor_hash = phase2.sha(manifest_path), phase2.sha(inspector), phase2.sha(auditor_path)
    helper_hash = phase2.sha(helper_path)
    manifest = phase2.load_json(manifest_path.read_text())
    expected_keys = {'schema_version', 'input_sha256', 'input_bundle_sha256',
                     'inspector_sha256', 'timestep_fs', 'segments'}
    optional_keys = {'frame_interval_steps', 'pressure_interval_steps'}
    if (not isinstance(manifest, dict) or not expected_keys <= set(manifest) or set(manifest)-expected_keys-optional_keys
            or manifest['schema_version'] != 1):
        raise ValueError('unsupported segment manifest')
    input_hash, bundle_hash = digest(manifest['input_sha256']), digest(manifest['input_bundle_sha256'])
    if digest(manifest['inspector_sha256']) != inspector_hash:
        raise ValueError('checkpoint inspector differs from manifest')
    dt = manifest['timestep_fs']
    if isinstance(dt, bool) or not isinstance(dt, (int, float)) or not math.isfinite(dt) or dt <= 0:
        raise ValueError('invalid timestep')
    segments = manifest['segments']
    if not isinstance(segments, list) or not segments:
        raise ValueError('at least one segment is required')
    frames_enabled = 'frame_interval_steps' in manifest
    cadence = manifest.get('frame_interval_steps')
    if (require_frames and not frames_enabled) or (frames_enabled and (type(cadence) is not int or cadence <= 0)):
        raise ValueError('structural frames and a positive cadence are required')
    trials_enabled = 'pressure_interval_steps' in manifest
    interval = manifest.get('pressure_interval_steps')
    if (require_trials and not trials_enabled) or (trials_enabled and (type(interval) is not int or interval <= 0)):
        raise ValueError('pressure trials and a positive interval are required')
    used, pins, summaries = set(), {}, []
    previous_end, previous_checkpoint, previous_header = 0, None, None
    previous_frame = None
    for index, segment in enumerate(segments, 1):
        segment_keys = {'start_step', 'end_step', 'start_checkpoint_sha256', 'history', 'checkpoint'}
        if (not isinstance(segment, dict) or set(segment) != segment_keys | ({'frames'} if frames_enabled else set())
                | ({'trials'} if trials_enabled else set())):
            raise ValueError('invalid segment record')
        start, end = segment['start_step'], segment['end_step']
        if type(start) is not int or type(end) is not int or start != previous_end or end <= start:
            raise ValueError('segment steps must be ordered and contiguous from zero')
        if segment['start_checkpoint_sha256'] != previous_checkpoint:
            raise ValueError('segment does not cite the preceding checkpoint')
        history = read_artifact(root, segment['history'], used)
        checkpoint = read_artifact(root, segment['checkpoint'], used)
        pins[history], pins[checkpoint] = phase2.sha(history), phase2.sha(checkpoint)
        geometry = phase2.verify_history(history, end-start)
        with history.open() as stream:
            header = phase2.load_json(next(stream))
            last = None
            for line in stream:
                last = phase2.load_json(line)
        if header['initial_step'] != start or last is None or last['final_step'] != end:
            raise ValueError('history endpoints differ from segment record')
        if previous_header is not None and any(header[key] != previous_header[key] for key in
                ('atoms', 'constraint_count', 'relative_tolerance', 'distance_unit', 'targets')):
            raise ValueError('constraint targets or history settings changed between segments')
        if frames_enabled:
            frames = read_artifact(root, segment['frames'], used)
            pins[frames] = phase2.sha(frames)
            first_frame, final_frame = frame_boundary(frames, start, end, header['atoms'], dt, cadence)
            if previous_frame is not None and first_frame != previous_frame:
                raise ValueError('structural frames do not match at the segment boundary')
            previous_frame = final_frame
        trial_summary = None
        if trials_enabled:
            trials = read_artifact(root, segment['trials'], used)
            pins[trials] = phase2.sha(trials)
            trial_summary = verify_trials(trials, start, end, interval)
        result = subprocess.run([str(inspector), str(checkpoint)], capture_output=True, text=True, timeout=60, check=False)
        if result.returncode:
            raise ValueError(f'checkpoint inspector rejected segment {index}: {result.stderr.strip()}')
        state = phase2.load_json(result.stdout)
        if (state.get('schema_version') != 1 or state.get('step') != end or state.get('barostat_steps') != end
                or state.get('atoms') != header['atoms'] or state.get('input_sha256') != input_hash
                or state.get('input_bundle_sha256') != bundle_hash
                or state.get('constraint_targets_sha256') != target_digest(header['targets'])
                or not math.isfinite(state['time_fs'])
                or not math.isclose(state['time_fs'], end*dt, rel_tol=1e-12, abs_tol=1e-9)):
            raise ValueError('checkpoint boundary, clock or input identity differs')
        if summaries and (state['structure_sha256'] != summaries[-1]['structure_sha256']
                          or state['constraint_targets_sha256'] != summaries[-1]['constraint_targets_sha256']):
            raise ValueError('checkpoint structure or constraint targets changed')
        summaries.append({'segment': index, 'start_step': start, 'end_step': end,
                          'checkpoint_sha256': pins[checkpoint], 'geometry': geometry,
                          'pressure_trials': trial_summary,
                          'structure_sha256': state['structure_sha256'],
                          'constraint_targets_sha256': state['constraint_targets_sha256']})
        previous_end, previous_checkpoint, previous_header = end, pins[checkpoint], header
    if (phase2.sha(manifest_path) != manifest_hash or phase2.sha(inspector) != inspector_hash
            or phase2.sha(auditor_path) != auditor_hash or phase2.sha(helper_path) != helper_hash):
        raise ValueError('manifest, inspector, auditor or helper changed during audit')
    if any(phase2.sha(path) != expected for path, expected in pins.items()):
        raise ValueError('segment artifact changed during audit')
    return {'schema_version': 1, 'status': 'segment_boundaries_verified',
            'scope': 'Artifact integrity and segment-boundary checks only; not proof of physical equilibration or actual causal use of a checkpoint.',
            'manifest_sha256': manifest_hash, 'inspector_sha256': inspector_hash, 'auditor_sha256': auditor_hash,
            'helper_sha256': helper_hash,
            'structural_frame_boundaries_checked': frames_enabled,
            'pressure_trial_records_checked': trials_enabled, 'segments': summaries}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--inspector', type=Path, required=True)
    parser.add_argument('--require-frames', action='store_true')
    parser.add_argument('--require-trials', action='store_true')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    try:
        report = audit(args.manifest, args.inspector, args.require_frames, args.require_trials)
    except Exception as error:
        report = {'schema_version': 1, 'status': 'failed', 'failure': str(error)}
    phase2.write_json(args.output, report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
