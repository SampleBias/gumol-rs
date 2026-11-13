#!/usr/bin/env python3
"""Assess completed engineering-pilot artifacts and describe WALP structure."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

import phase2
import phase2_npt_membrane_pilot as pilot

WALP_ANALYSIS = Path(__file__).with_name('phase2_walp_structure.py').resolve()


def verified_outputs(root, hashes):
    if not isinstance(hashes, dict) or not hashes:
        raise ValueError('pilot output hashes missing')
    for name, expected in hashes.items():
        path = (root/name).resolve()
        try:
            path.relative_to(root)
        except ValueError as error:
            raise ValueError('pilot output path escapes the pilot directory') from error
        if not path.is_file() or phase2.sha(path) != expected:
            raise ValueError(f'pilot output differs: {name}')


def summarize_case(case, audit, process):
    wall = case.get('process_wall_seconds')
    segments = audit.get('segments', [])
    if (case.get('steps') != 1000 or case.get('pressure_trials') != 250
            or case.get('structural_frames') != 11 or case.get('equilibration_status') != 'not_assessed'
            or isinstance(wall, bool) or not isinstance(wall, (int, float))
            or not math.isfinite(wall) or wall <= 0 or wall != process.get('wall_seconds')
            or process.get('exit_code') != 0
            or audit.get('status') != 'segment_boundaries_verified'
            or audit.get('structural_frame_boundaries_checked') is not True
            or audit.get('pressure_trial_records_checked') is not True
            or [(s.get('start_step'), s.get('end_step')) for s in segments] != [(0, 500), (500, 1000)]
            or any(s.get('geometry', {}).get('status') != 'passed'
                   or s.get('pressure_trials', {}).get('trials') != 125 for s in segments)):
        raise ValueError('pilot case, process or segment audit is incomplete')
    accepted = [s['pressure_trials'].get('accepted') for s in segments]
    if (any(type(x) is not int or not 0 <= x <= 125 for x in accepted)
            or sum(accepted) != case.get('accepted_trials')):
        raise ValueError('pressure acceptance totals differ')
    errors = [s['geometry'].get('maximum_relative_error') for s in segments]
    if (any(isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) or x < 0
            for x in errors) or max(errors) != case.get('maximum_relative_constraint_error')):
        raise ValueError('constraint error differs from the segment audit')
    # 1000 steps at 1 fs equals 0.001 ns; a 50 ns replica is 50,000 such blocks.
    return {'system': case['system'], 'pilot_simulated_ps': 1.0, 'process_wall_seconds': wall,
            'indicative_ns_per_day': 86.4/wall,
            'illustrative_days_per_50ns_replica': wall*50000/86400,
            'pressure_trials': 250, 'accepted_trials': sum(accepted),
            'maximum_relative_constraint_error': case['maximum_relative_constraint_error'],
            'equilibration_status': 'not_assessed'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pilot', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root, output = args.pilot.resolve(), args.output.resolve()
    if output == root or root in output.parents:
        raise ValueError('assessment output must be outside the pilot directory')
    manifest_path = root/'manifest.json'
    if not manifest_path.is_file():
        raise ValueError('completed pilot manifest is not available')
    manifest_hash = phase2.sha(manifest_path)
    manifest = phase2.load_json(manifest_path.read_text())
    if manifest.get('status') != 'bounded_engineering_pilots_completed_equilibration_open':
        raise ValueError('pilot did not complete both engineering cases')
    protocol = phase2.load_json(pilot.PROTOCOL.read_text())
    pilot.validate_settings(protocol)
    inputs = manifest.get('input_sha256', {})
    if inputs.get(str(pilot.PROTOCOL)) != phase2.sha(pilot.PROTOCOL):
        raise ValueError('pilot protocol hash differs')
    tops = {'popc': pilot.BASE/'full-popc-source/popc-pairs-normalized.prmtop',
            'walp': pilot.BASE/'walp-assembly-1/walp23-popc.prmtop'}
    for path in tops.values():
        if inputs.get(str(path)) != phase2.sha(path):
            raise ValueError('pilot topology differs from the recorded input')
    hashes = manifest.get('output_sha256')
    verified_outputs(root, hashes)
    cases = manifest.get('cases', [])
    if len(cases) != 2 or {x.get('system') for x in cases} != {'popc', 'walp'}:
        raise ValueError('pilot does not contain the two expected systems')
    rows = []
    for case in cases:
        name = case['system']
        required = [f'{name}/native/audit.json', f'{name}/native/manifest.json',
                    f'{name}/native/process.json', f'{name}/structural-input.jsonl',
                    f'{name}/structure/manifest.json', f'{name}/structure/observables.csv']
        if any(item not in hashes for item in required):
            raise ValueError(f'{name} pilot required output hash missing')
        audit = phase2.load_json((root/required[0]).read_text())
        if (audit.get('manifest_sha256') != phase2.sha(root/required[1])
                or audit.get('auditor_sha256') != protocol['auditor_sha256']
                or audit.get('inspector_sha256') != protocol['inspector_binary_sha256']):
            raise ValueError(f'{name} audit identity differs from the pilot protocol')
        structural = phase2.load_json((root/required[4]).read_text())
        if (structural.get('status') != 'descriptive_series_completed' or structural.get('frames') != 11
                or structural.get('equilibration_status') != 'not_assessed'
                or structural.get('observables_sha256') != phase2.sha(root/required[5])
                or structural.get('input_sha256', {}).get(str(root/required[3])) != phase2.sha(root/required[3])):
            raise ValueError(f'{name} structural analysis is incomplete')
        rows.append(summarize_case(case, audit, phase2.load_json((root/required[2]).read_text())))
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'pilot_manifest_sha256': manifest_hash,
              'assessment_source_sha256': phase2.sha(Path(__file__).resolve()),
              'scope': 'Descriptive engineering pilot and illustrative compute arithmetic only.',
              'limitations': 'One 1 ps run per system includes setup and checkpoint overhead. Rates are '
                             'not sustained or accelerator benchmarks, and arithmetic extrapolations '
                             'exclude equilibration, retries, storage, queueing and parallel scaling. '
                             'No equilibration or physical acceptance is assessed.', 'cases': rows}
    try:
        analysis_sha = phase2.sha(WALP_ANALYSIS)
        walp_out = output/'walp-structure'
        command = [sys.executable, str(WALP_ANALYSIS), '--topology', str(tops['walp']), '--frames',
                   str(root/'walp/structural-input.jsonl'), '--output', str(walp_out)]
        with (output/'walp.stdout').open('x') as stdout, (output/'walp.stderr').open('x') as stderr:
            result = subprocess.run(command, stdout=stdout, stderr=stderr, timeout=600, check=False)
        if result.returncode:
            raise ValueError(f'WALP structural diagnostic failed: {result.returncode}')
        walp = phase2.load_json((walp_out/'manifest.json').read_text())
        if (walp.get('status') != 'descriptive_walp_series_completed' or walp.get('frames') != 11
                or walp.get('equilibration_status') != 'not_assessed'):
            raise ValueError('WALP structural diagnostic is incomplete')
        if phase2.sha(manifest_path) != manifest_hash or phase2.sha(WALP_ANALYSIS) != analysis_sha:
            raise ValueError('assessment input changed')
        verified_outputs(root, hashes)
        report.update(status='engineering_pilot_assessment_completed_equilibration_open',
                      analysis_sha256=analysis_sha, walp_structure_manifest_sha256=phase2.sha(walp_out/'manifest.json'))
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'cases')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except Exception as error:
        print(json.dumps({'status': 'preflight_blocked', 'failure': str(error)}), file=sys.stderr, flush=True)
        raise SystemExit(1)
