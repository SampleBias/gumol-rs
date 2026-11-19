#!/usr/bin/env python3
"""Check bounded GPU pilot captures; this does not establish ensemble validity."""
import argparse
import hashlib
import json
import math
from pathlib import Path


def number(value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError('expected a finite number')
    return value


def vectors(value, count):
    if not isinstance(value, list) or len(value) != count:
        raise ValueError('invalid vector count')
    for vector in value:
        if not isinstance(vector, list) or len(vector) != 3:
            raise ValueError('invalid vector shape')
        for item in vector:
            yield number(item)


def compare_backends(data, atoms, step):
    if data.get('step') != step:
        raise ValueError('incorrect comparison step')
    gpu = list(vectors(data['gpu_forces_kj_mol_nm'], atoms))
    cpu = list(vectors(data['cpu_forces_kj_mol_nm'], atoms))
    if any(abs(g - c) > 0.01 + 1e-4 * abs(c) for g, c in zip(gpu, cpu)):
        raise ValueError('CPU/GPU force comparison failed')
    number(data['shared_energy_kj_mol'])


def check_counter_snapshot(snapshot):
    for kind in ('pair', 'coulomb'):
        value = snapshot.get(kind)
        if (not isinstance(value, list) or len(value) != 3
                or any(type(n) is not int or n < 0 for n in value)):
            raise ValueError('invalid GPU counters')
        if value[1:] != [0, 0]:
            raise ValueError('GPU fallback or device error')


def check_counters(snapshots):
    for snapshot in snapshots:
        check_counter_snapshot(snapshot)
    for start, end in ((0, 1), (1, 2), (3, 4)):
        for kind in ('pair', 'coulomb'):
            if snapshots[end][kind][0] <= snapshots[start][kind][0]:
                raise ValueError('GPU inactivity during segment')
    for left, right in zip(snapshots, snapshots[1:]):
        if any(right[kind][0] < left[kind][0] for kind in ('pair', 'coulomb')):
            raise ValueError('GPU counters moved backwards')


def check_counter_history(path, start, count):
    snapshots = rows(path)
    if [s.get('step') for s in snapshots] != list(range(start, start + count + 1)):
        raise ValueError('incomplete GPU counter history')
    for snapshot in snapshots:
        check_counter_snapshot(snapshot)
    for previous, current in zip(snapshots, snapshots[1:]):
        if any(current[kind][0] <= previous[kind][0] for kind in ('pair', 'coulomb')):
            raise ValueError('GPU force counters did not advance on a completed step')
    return snapshots[0], snapshots[-1]


def compare_replay(main, replay, atoms, start, count):
    expected = list(range(start, start + count))
    if [x.get('step') for x in main] != expected or [x.get('step') for x in replay] != expected:
        raise ValueError('incomplete replay states')
    for left, right in zip(main, replay):
        for field, size, limit in (('positions_nm', atoms, 1e-4),
                                   ('velocities_nm_ps', atoms, 0.01),
                                   ('box_nm', 1, 1e-8)):
            a = [left[field]] if field == 'box_nm' else left[field]
            b = [right[field]] if field == 'box_nm' else right[field]
            if any(abs(x - y) > limit for x, y in zip(vectors(a, size), vectors(b, size))):
                raise ValueError(f'replay differs: {field}')


def checkpoint(path, expected_step):
    envelope = json.loads(path.read_text())
    payload = envelope.get('payload')
    if (envelope.get('version') != 1
            or envelope.get('component') != 'experimental-molecular-npt'
            or not isinstance(payload, str)
            or hashlib.sha256(payload.encode()).hexdigest() != envelope.get('sha256')):
        raise ValueError('invalid checkpoint envelope')
    state = json.loads(payload)
    phase = json.loads(state['phase'])['phase']
    if phase.get('step') != str(expected_step):
        raise ValueError('checkpoint step differs')
    thermostat, barostat = state['thermostat'], state['barostat']
    if (thermostat.get('algorithm') != 'rand_xorshift-0.3.0'
            or not isinstance(thermostat.get('state'), dict)
            or barostat.get('algorithm') != 'rand_xorshift-0.3.0'
            or not isinstance(barostat.get('rng'), dict)
            or barostat.get('steps') != str(expected_step)):
        raise ValueError('invalid checkpoint random state or proposal counter')
    return thermostat, barostat


def verify_file(root, record, name):
    if not isinstance(record, dict) or record.get('path') != name:
        raise ValueError('unexpected manifest path')
    path = root / name
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != record.get('sha256'):
        raise ValueError('manifest file digest differs')
    return path


def rows(path):
    with path.open() as stream:
        return [json.loads(line) for line in stream]


def check_history(path, start, count, constraints):
    data = rows(path)
    if len(data) != count + 2:
        raise ValueError('incomplete constraint history')
    header, *entries, end = data
    if (header.get('kind') != 'constraint-history' or header.get('initial_step') != start
            or header.get('constraint_count') != constraints
            or end.get('kind') != 'end' or end.get('final_step') != start + count
            or end.get('completed_steps') != count):
        raise ValueError('invalid constraint history boundaries')
    for step, item in enumerate(entries, start + 1):
        if (item.get('kind') != 'step' or item.get('step') != step
                or item.get('constraint_count') != constraints
                or not 0 <= number(item.get('maximum_relative_error')) <= 1e-4):
            raise ValueError('invalid constraint history step')


def audit(root):
    manifest = json.loads((root / 'manifest.json').read_text())
    if [(s['start_step'], s['end_step']) for s in manifest['segments']] != [(0, 500), (500, 1000)]:
        raise ValueError('incorrect segment boundaries')
    for index, segment in enumerate(manifest['segments'], 1):
        for kind in ('history', 'checkpoint', 'frames', 'trials'):
            verify_file(root, segment[kind], f'{kind}-{index}.json' if kind == 'checkpoint'
                        else f'{kind}-{index}.jsonl')
    if (manifest['segments'][0]['start_checkpoint_sha256'] is not None
            or manifest['segments'][1]['start_checkpoint_sha256']
            != manifest['segments'][0]['checkpoint']['sha256']):
        raise ValueError('checkpoint chain differs')
    first = verify_file(root, manifest['continuation_replay_checkpoint'],
                        'continuation-replay-checkpoint.json')
    second = verify_file(root, manifest['replay_checkpoint'], 'replay-checkpoint.json')
    if checkpoint(first, 508) != checkpoint(second, 508):
        raise ValueError('replay random states or barostat counters differ')
    check_counters([manifest['device_counters_before_first'], manifest['device_counters_after_first'],
                    manifest['device_counters_after_second'], manifest['device_counters_before_replay'],
                    manifest['device_counters_after_replay']])
    counter_files = manifest['counter_files']
    if not isinstance(counter_files, list) or len(counter_files) != 3:
        raise ValueError('missing GPU counter files')
    boundaries = []
    for spec, name, start, count in zip(counter_files,
                                        ('gpu-counters-1.jsonl', 'gpu-counters-2.jsonl',
                                         'gpu-counters-replay.jsonl'),
                                        (0, 500, 500), (500, 500, 8)):
        boundaries.append(check_counter_history(verify_file(root, spec, name), start, count))
    for index, (first, last) in enumerate(boundaries):
        for kind in ('pair', 'coulomb'):
            lower = (manifest['device_counters_before_first'], manifest['device_counters_after_first'],
                     manifest['device_counters_before_replay'])[index][kind][0]
            upper = (manifest['device_counters_after_first'], manifest['device_counters_after_second'],
                     manifest['device_counters_after_replay'])[index][kind][0]
            if first[kind][0] < lower or last[kind][0] > upper:
                raise ValueError('GPU counter history differs from manifest boundaries')
    for index in (1, 2):
        check_history(root / f'history-{index}.jsonl', (index - 1) * 500, 500, 25856)
        timings = rows(root / f'timings-{index}.jsonl')
        if [t.get('step') for t in timings] != list(range((index - 1) * 500 + 1, index * 500 + 1)):
            raise ValueError('incomplete timings')
        if any(number(t.get('seconds')) < 0 for t in timings):
            raise ValueError('invalid timing')
        trials = rows(root / f'trials-{index}.jsonl')
        if ([t.get('step') for t in trials] != list(range((index - 1) * 500 + 4, index * 500 + 1, 4))
                or any(type(t.get('accepted')) is not bool for t in trials)):
            raise ValueError('incomplete pressure trials')
    compare_backends(json.loads((root / 'backend-initial.json').read_text()), 32512, 0)
    compare_backends(json.loads((root / 'backend-final.json').read_text()), 32512, 1000)
    check_history(root / 'replay-history.jsonl', 500, 8, 25856)
    compare_replay(rows(root / 'continuation-replay-states.jsonl'), rows(root / 'replay-states.jsonl'),
                   32512, 501, 8)
    actual = rows(root / 'replay-trials.jsonl')
    original = [t for t in rows(root / 'trials-2.jsonl') if t['step'] <= 508]
    if ([t.get('step') for t in actual] != [504, 508]
            or [t.get('accepted') for t in actual] != [t['accepted'] for t in original]):
        raise ValueError('replay trial decisions differ')
    return {'status': 'provisional_capture_checks_passed', 'steps': 1000,
            'limitations': 'Potential energy uses the shared CPU implementation; input provenance, '
                           'equilibration, physical acceptance and long-run '
                           'stability are not established by this audit.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.directory)))


if __name__ == '__main__':
    main()
