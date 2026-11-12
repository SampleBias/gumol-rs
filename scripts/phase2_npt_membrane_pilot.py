#!/usr/bin/env python3
"""Run two bounded membrane engineering pilots after all recorded gates pass."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys

import phase2
import phase2_npt_segment_audit
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

PROTOCOL = GATE/'npt-membrane-pilot-v1.json'
SMOKE_PROTOCOL = GATE/'npt-membrane-pilot-smoke-v1.json'
SOURCE = RECOVERY/'npt-restart-candidate-v2'
PILOT_SOURCE = GATE/'npt-membrane-pilot.rs'
PILOT_BINARY = SOURCE/'target/release/examples/phase2_npt_membrane_pilot'
INSPECTOR = SOURCE/'target/release/examples/phase2_npt_checkpoint_inspect'
PRESSURE = RECOVERY/'fresh-membrane-pressure-v1'
RESTART = RECOVERY/'npt-restart-membrane-validation-v2'
SMOKE = RECOVERY/'npt-membrane-pilot-smoke-v1'
STRUCTURE_SMOKE = RECOVERY/'npt-pilot-structure-smoke-v1'
WATER = RECOVERY/'matched-water-ensemble-long-v1'
FINAL_REPORT = GATE/'MATCHED_WATER_ENSEMBLE_FINAL_20261112.md'


def validate_water_assessment(water, finalizer, manifest_hash):
    if (water.get('status') != 'matched_water_engineering_screens_passed_qualification_open'
            or finalizer.get('status') != 'final_summary_written'
            or finalizer.get('investigation_status') != water.get('status')
            or finalizer.get('investigation_manifest_sha256') != manifest_hash):
        raise ValueError('completed and independently finalized passing water assessment is required')
    cases = water.get('cases', [])
    if (len(cases) != 6 or {(c.get('timestep_fs'), c.get('replica')) for c in cases}
            != {(dt, replica) for dt in (1, 2) for replica in (1, 2, 3)}
            or any(type(c.get('timestep_fs')) is not int or type(c.get('replica')) is not int
                   or c.get('status') != 'completed' or c.get('worker_exit_code') != 0
                   or c.get('worker_timed_out') for c in cases)):
        raise ValueError('all six water cases must complete')
    assessments = water.get('ensemble_assessment', {})
    if any(assessments.get(str(dt), {}).get('status') != 'engineering_screen_passed' for dt in (1, 2)):
        raise ValueError('both original water ensemble screens must pass')


def verify_water_outputs(water):
    files = []
    for case in water['cases']:
        directory = (WATER/f"{case['timestep_fs']}fs-{case['replica']}").resolve()
        hashes = case.get('output_sha256', {})
        if not isinstance(hashes, dict) or not hashes:
            raise ValueError('water case output hashes are missing')
        for name, expected in hashes.items():
            path = (directory/name).resolve()
            try:
                path.relative_to(directory)
            except ValueError as error:
                raise ValueError('water output path escapes case directory') from error
            if not path.is_file() or phase2.sha(path) != expected:
                raise ValueError(f'water output hash differs: {path}')
            files.append(path)
    if not files:
        raise ValueError('water output hashes are missing')
    return files


def check_integrated_source():
    if phase2.sha(ROOT/'Cargo.lock') != phase2.sha(SOURCE/'Cargo.lock'):
        raise ValueError('integrated and validated dependency locks differ')
    for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
        candidate_files = {p.relative_to(SOURCE) for p in (SOURCE/crate/'src').rglob('*.rs')}
        target_files = {p.relative_to(ROOT) for p in (ROOT/crate/'src').rglob('*.rs')}
        if candidate_files != target_files:
            raise ValueError('integrated and validated source file sets differ')
        for name in candidate_files:
            candidate, target = SOURCE/name, ROOT/name
            if not target.is_file() or phase2.sha(target) != phase2.sha(candidate):
                raise ValueError('restart candidate must be integrated and revalidated before the pilot')


def validate_settings(protocol):
    expected = {'cases': ['popc', 'walp'], 'steps_per_system': 1000, 'segment_steps': 500,
                'timestep_fs': 1, 'temperature_k': 303.15, 'pressure_bar': 1,
                'thermostat_tau_fs': 100, 'thermostat_seeds': {'popc': 20261202, 'walp': 20261203},
                'barostat_seeds': {'popc': 20261111, 'walp': 20261112},
                'pressure_interval_steps': 4, 'maximum_volume_change_angstrom3': 100,
                'frame_interval_steps': 100,
                'resources': {'cpu_threads': 1, 'address_limit_bytes': 6442450944,
                              'wall_limit_seconds_per_system': 21600,
                              'postprocess_wall_seconds_per_system': 600,
                              'minimum_free_bytes': 3221225472, 'parallel_workers': 1}}
    if any(protocol.get(key) != value for key, value in expected.items()):
        raise ValueError('pilot protocol differs from the built-in explicitly frozen settings')


def combine_frames(native, output):
    with output.open('x') as out:
        with (native/'frames-1.jsonl').open() as first:
            shutil.copyfileobj(first, out)
        with (native/'frames-2.jsonl').open() as second:
            if not next(second, None):
                raise ValueError('second segment has no initial boundary frame')
            shutil.copyfileobj(second, out)
        out.flush()
        os.fsync(out.fileno())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    validate_settings(protocol)
    checks = [(PRESSURE/'manifest.json', 'fresh_pressure_manifest_sha256'),
              (RESTART/'manifest.json', 'restart_validation_manifest_sha256'),
              (GATE/'npt-restart-candidate-v2.patch', 'candidate_patch_sha256'),
              (PILOT_SOURCE, 'pilot_source_sha256'),
              (SOURCE/'examples/phase2_npt_membrane_pilot.rs', 'pilot_source_sha256'),
              (PILOT_BINARY, 'pilot_binary_sha256'), (INSPECTOR, 'inspector_binary_sha256'),
              (ROOT/'scripts/phase2_npt_segment_audit.py', 'auditor_sha256'),
              (SMOKE_PROTOCOL, 'smoke_protocol_sha256'), (SMOKE/'manifest.json', 'smoke_manifest_sha256'),
              (STRUCTURE_SMOKE/'structure/manifest.json', 'structure_smoke_manifest_sha256'),
              (ROOT/'scripts/phase2_membrane_structure_series.py', 'structure_series_sha256'),
              (ROOT/'scripts/phase2_membrane_structure_diagnostic.py', 'structure_diagnostic_sha256'),
              (GATE/'membrane-structure-diagnostic-v1.json', 'structure_protocol_sha256')]
    for path, key in checks:
        if phase2.sha(path) != protocol[key]:
            raise ValueError(f'pilot input differs from protocol: {path}')
    pressure = phase2.load_json((PRESSURE/'manifest.json').read_text())
    restart = phase2.load_json((RESTART/'manifest.json').read_text())
    smoke = phase2.load_json((SMOKE/'manifest.json').read_text())
    structure_smoke = phase2.load_json((STRUCTURE_SMOKE/'structure/manifest.json').read_text())
    if (pressure['status'] != 'fresh_saved_state_pressure_checks_passed'
            or restart['status'] != 'split_checkpoint_controls_passed'
            or smoke['status'] != 'pilot_driver_smoke_passed'
            or smoke['input_sha256'].get(str(SMOKE_PROTOCOL)) != phase2.sha(SMOKE_PROTOCOL)
            or smoke['input_sha256'].get(str(PILOT_BINARY)) != phase2.sha(PILOT_BINARY)):
        raise ValueError('pressure, restart or pilot-driver smoke prerequisite did not pass')
    structure_frames = STRUCTURE_SMOKE/'frames.jsonl'
    if (structure_smoke.get('status') != 'descriptive_series_completed' or structure_smoke.get('frames') != 5
            or structure_smoke.get('equilibration_status') != 'not_assessed'
            or structure_smoke['input_sha256'].get(str(structure_frames)) != phase2.sha(structure_frames)
            or structure_smoke['input_sha256'].get(str(ROOT/'scripts/phase2_membrane_structure_series.py'))
                != phase2.sha(ROOT/'scripts/phase2_membrane_structure_series.py')
            or structure_smoke['observables_sha256'] != phase2.sha(STRUCTURE_SMOKE/'structure/observables.csv')):
        raise ValueError('structural-analysis smoke prerequisite did not pass')
    combined_hash = hashlib.sha256()
    with (SMOKE/'native/frames-1.jsonl').open('rb') as first:
        for chunk in iter(lambda: first.read(1024*1024), b''):
            combined_hash.update(chunk)
    with (SMOKE/'native/frames-2.jsonl').open('rb') as second:
        if not second.readline():
            raise ValueError('smoke second segment lacks its boundary frame')
        for chunk in iter(lambda: second.read(1024*1024), b''):
            combined_hash.update(chunk)
    if combined_hash.hexdigest() != phase2.sha(structure_frames):
        raise ValueError('structural-analysis smoke did not use the audited pilot frames')
    smoke_outputs = smoke.get('output_sha256', {})
    if not smoke_outputs:
        raise ValueError('pilot-driver smoke output hashes are missing')
    for name, expected in smoke_outputs.items():
        path = (SMOKE/name).resolve()
        try:
            path.relative_to(SMOKE.resolve())
        except ValueError as error:
            raise ValueError('pilot-driver smoke output path escapes its directory') from error
        if phase2.sha(path) != expected:
            raise ValueError('pilot-driver smoke output changed')
    water_path, finalizer_path = WATER/'manifest.json', WATER/'finalization-v1/manifest.json'
    if not water_path.is_file() or not finalizer_path.is_file():
        raise ValueError('water investigation and its independent finalizer have not completed')
    water, finalizer = (phase2.load_json(path.read_text()) for path in (water_path, finalizer_path))
    validate_water_assessment(water, finalizer, phase2.sha(water_path))
    if (finalizer.get('report') != str(FINAL_REPORT)
            or finalizer.get('report_sha256') != phase2.sha(FINAL_REPORT)):
        raise ValueError('final water assessment report differs')
    water_outputs = verify_water_outputs(water)
    check_integrated_source()
    parent = output.parent
    while not parent.exists():
        parent = parent.parent
    if shutil.disk_usage(parent).free < protocol['resources']['minimum_free_bytes']:
        raise ValueError('insufficient free space for the bounded pilot')
    tops = {'popc': BASE/'full-popc-source/popc-pairs-normalized.prmtop',
            'walp': BASE/'walp-assembly-1/walp23-popc.prmtop'}
    coords = {'popc': POPC/'reconstructed-v1/100000/frame.inpcrd',
              'walp': BASE/'walp-refine-5/stage-2.inpcrd'}
    frames = {'popc': PRESSURE/'popc-pressure-input.json', 'walp': PRESSURE/'walp-fresh/state-2010.json'}
    for path in (*tops.values(), *coords.values()):
        if pressure['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'physical ingredient differs: {path}')
    for path in frames.values():
        if pressure['output_sha256'].get(str(path.relative_to(PRESSURE))) != phase2.sha(path):
            raise ValueError(f'initial frame differs: {path}')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'],
              'limitations': protocol['limitations'], 'cases': []}
    try:
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                 ROOT/'scripts/phase2_fresh_membrane_pressure.py',
                 ROOT/'scripts/phase2_membrane_structure_series.py',
                 ROOT/'scripts/phase2_membrane_structure_diagnostic.py',
                 GATE/'membrane-structure-diagnostic-v1.json', PROTOCOL,
                 *[path for path, _ in checks], structure_frames, STRUCTURE_SMOKE/'structure/observables.csv',
                 water_path, finalizer_path,
                 FINAL_REPORT, *tops.values(), *coords.values(), *frames.values(), ROOT/'Cargo.lock']
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
        pins = phase2.snapshot_sources(list(dict.fromkeys(files)), output)
        report['input_sha256'] = pins
        report['verified_water_output_count'] = len(water_outputs)
        for name, start in (('popc', 1000), ('walp', 2010)):
            case = output/name
            case.mkdir()
            native = case/'native'
            resources = protocol['resources']
            run([PILOT_BINARY, tops[name], coords[name], frames[name], str(start), name, native, INSPECTOR,
                 phase2.sha(PRESSURE/'manifest.json'), phase2.sha(PROTOCOL), 'pilot'], native,
                resources['wall_limit_seconds_per_system'], resources['address_limit_bytes'], parse_json=False)
            audited = phase2_npt_segment_audit.audit(native/'manifest.json', INSPECTOR,
                                                      require_frames=True, require_trials=True)
            phase2.write_json(native/'audit.json', audited)
            segments = audited['segments']
            if ([(s['start_step'], s['end_step']) for s in segments] != [(0, 500), (500, 1000)]
                    or sum(s['pressure_trials']['trials'] for s in segments) != 250):
                raise ValueError(f'{name} pilot segment or pressure schedule differs')
            combined = case/'structural-input.jsonl'
            combine_frames(native, combined)
            structure = case/'structure'
            run([sys.executable, ROOT/'scripts/phase2_membrane_structure_series.py', '--topology', tops[name],
                 '--frames', combined, '--kind', name, '--output', structure], structure.parent/'structure-process',
                resources['postprocess_wall_seconds_per_system'], resources['address_limit_bytes'], parse_json=False)
            structural = phase2.load_json((structure/'manifest.json').read_text())
            if structural.get('status') != 'descriptive_series_completed' or structural.get('frames') != 11:
                raise ValueError(f'{name} structural series is incomplete')
            row = {'system': name, 'steps': 1000,
                   'process_wall_seconds': phase2.load_json((native/'process.json').read_text())['wall_seconds'],
                   'pressure_trials': 250,
                   'accepted_trials': sum(s['pressure_trials']['accepted'] for s in segments),
                   'maximum_relative_constraint_error': max(s['geometry']['maximum_relative_error'] for s in segments),
                   'structural_frames': structural['frames'], 'equilibration_status': 'not_assessed'}
            report['cases'].append(row)
            print(json.dumps(row), flush=True)
        if any(phase2.sha(path) != value for path, value in pins.items()):
            raise ValueError('pilot input changed during execution')
        verify_water_outputs(water)
        check_integrated_source()
        report['status'] = 'bounded_engineering_pilots_completed_equilibration_open'
    except Exception as error:
        report['failure'] = str(error)
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                               if p.is_file() and 'sources' not in p.relative_to(output).parts}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except Exception as error:
        print(json.dumps({'status': 'preflight_blocked', 'failure': str(error)}), file=sys.stderr, flush=True)
        raise SystemExit(1)
