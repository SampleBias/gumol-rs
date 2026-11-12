#!/usr/bin/env python3
"""Assess an isolated Ewald loop candidate against retained membrane controls."""
import argparse
import json
import math
from pathlib import Path
import statistics

import numpy as np
import phase2
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

PROTOCOL = GATE/'ewald-chunk-candidate-v1.json'
NATIVE = RECOVERY/'matched-membrane-native-v1'
PRESSURE = RECOVERY/'fresh-membrane-pressure-v1'
BASELINE_PROFILE = RECOVERY/'popc-moving-profile-v1'
SOURCE = RECOVERY/'ewald-chunk-candidate-v1/source'


def maximum_difference(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('invalid or different-shaped comparison data')
    return float(np.max(np.abs(a-b)))


def compare_capture(actual, expected, limits):
    if (actual['completed_steps'] != expected['completed_steps']
            or actual['atoms'] != expected['atoms'] or actual['constraints'] != expected['constraints']
            or len(actual['trials']) != len(expected['trials'])):
        raise ValueError('trajectory dimensions differ')
    force = maximum_difference(actual['initial_forces_kj_mol_nm'], expected['initial_forces_kj_mol_nm'])
    if force > limits['force_abs_kj_mol_nm']:
        raise ValueError(f'initial forces differ: {force}')
    maxima = {'position_abs_nm': 0., 'velocity_abs_nm_ps': 0., 'box_abs_nm': 0.,
              'energy_change_abs_kj_mol': 0., 'cost_abs': 0.}
    states = [(actual['initial'], expected['initial'])]
    for a, b in zip(actual['trials'], expected['trials']):
        if (a['step'] != b['step'] or a['accepted'] != b['accepted']
                or a['uniform'] != b['uniform'] or a['scale'] != b['scale']):
            raise ValueError(f'pressure schedule or decision differs at step {a["step"]}')
        energy_error = abs(a['energy_change_kj_mol']-b['energy_change_kj_mol'])
        cost_error = abs(a['cost']-b['cost'])
        if (not math.isfinite(energy_error) or not math.isfinite(cost_error)
                or energy_error > limits['energy_change_abs_kj_mol']
                    + limits['energy_change_relative']*abs(b['energy_change_kj_mol'])
                or cost_error > limits['cost_abs']):
            raise ValueError(f'pressure energy or cost differs at step {a["step"]}')
        maxima['energy_change_abs_kj_mol'] = max(maxima['energy_change_abs_kj_mol'], energy_error)
        maxima['cost_abs'] = max(maxima['cost_abs'], cost_error)
        states.append((a['state'], b['state']))
    for a, b in states:
        for key, metric in (('positions_nm', 'position_abs_nm'),
                            ('velocities_nm_ps', 'velocity_abs_nm_ps'), ('box_nm', 'box_abs_nm')):
            difference = maximum_difference(a[key], b[key])
            maxima[metric] = max(maxima[metric], difference)
            if difference > limits[metric]:
                raise ValueError(f'{metric} exceeds limit: {difference}')
    return {'initial_force_abs_kj_mol_nm': force, 'maxima': maxima,
            'decisions': [row['accepted'] for row in actual['trials']]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    candidate_ewald = SOURCE/'gumol-core/src/energy/global/ewald.rs'
    if (phase2.sha(ROOT/'gumol-core/src/energy/global/ewald.rs') != protocol['baseline_ewald_sha256']
            or phase2.sha(candidate_ewald) != protocol['candidate_ewald_sha256']
            or phase2.sha(NATIVE/'manifest.json') != protocol['baseline_native_manifest_sha256']
            or phase2.sha(BASELINE_PROFILE/'manifest.json') != protocol['baseline_moving_profile_manifest_sha256']):
        raise ValueError('candidate or baseline inputs differ from the protocol')
    native = phase2.load_json((NATIVE/'manifest.json').read_text())
    baseline = phase2.load_json((BASELINE_PROFILE/'manifest.json').read_text())
    if (native['status'] != 'native_trajectories_and_schedules_captured'
            or baseline['status'] != 'moving_state_profile_completed'):
        raise ValueError('baseline capture did not complete')
    binaries = {name: SOURCE/'target/release/examples'/name for name in
                ('phase2_matched_membrane_trajectory', 'phase2_popc_moving_profile')}
    frames = {'popc': PRESSURE/'popc-pressure-input.json', 'walp': PRESSURE/'walp-fresh/state-2010.json'}
    tops = {'popc': BASE/'full-popc-source/popc-pairs-normalized.prmtop',
            'walp': BASE/'walp-assembly-1/walp23-popc.prmtop'}
    coords = {'popc': POPC/'reconstructed-v1/100000/frame.inpcrd',
              'walp': BASE/'walp-refine-5/stage-2.inpcrd'}
    original_captures = {name: NATIVE/name/'native/capture.json' for name in protocol['cases']}
    for path in original_captures.values():
        if phase2.sha(path) != native['output_sha256'][str(path.relative_to(NATIVE))]:
            raise ValueError('baseline trajectory differs')
    for path in (*frames.values(), *tops.values(), *coords.values()):
        if native['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'baseline physical input differs: {path}')
    for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
        for candidate in (SOURCE/crate/'src').rglob('*.rs'):
            original = ROOT/candidate.relative_to(SOURCE)
            if candidate != candidate_ewald and phase2.sha(candidate) != phase2.sha(original):
                raise ValueError(f'candidate contains an unrelated source difference: {candidate}')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'],
              'limitations': protocol['limitations'], 'cases': []}
    try:
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py', PROTOCOL,
                 NATIVE/'manifest.json', BASELINE_PROFILE/'manifest.json', candidate_ewald,
                 *binaries.values(), *frames.values(), *tops.values(), *coords.values(),
                 *original_captures.values()]
        pins = phase2.snapshot_sources(files, output)
        report['input_sha256'] = pins
        resources = protocol['resources']
        for name, start in (('popc', 1000), ('walp', 2010)):
            directory = output/name
            run([binaries['phase2_matched_membrane_trajectory'], tops[name], coords[name],
                 frames[name], str(start), directory], directory, resources['wall_limit_seconds_per_case'],
                resources['address_limit_bytes'], parse_json=False)
            geometry = phase2.verify_history(directory/'constraints.jsonl', protocol['steps'])
            actual = phase2.load_json((directory/'capture.json').read_text())
            expected = phase2.load_json(original_captures[name].read_text())
            comparison = compare_capture(actual, expected, protocol['limits'])
            report['cases'].append({'name': name, 'geometry': geometry, 'comparison': comparison})
            print(json.dumps(report['cases'][-1]), flush=True)
        directory = output/'moving-profile'
        run([binaries['phase2_popc_moving_profile'], tops['popc'], coords['popc'], frames['popc'],
             '1000', directory], directory, resources['wall_limit_seconds_per_case'],
            resources['address_limit_bytes'], parse_json=False)
        capture = phase2.load_json((directory/'capture.json').read_text())
        phase2.verify_history(directory/'constraints.jsonl', protocol['steps'])
        if capture['completed_steps'] != protocol['steps'] or len(capture['samples']) != protocol['steps']:
            raise ValueError('candidate moving profile incomplete')
        metrics = ('propagate_seconds', 'cold_reciprocal_seconds',
                   'coulomb_after_reciprocal_seconds', 'non_coulomb_seconds')
        values = {key: statistics.median(s[key] for s in capture['samples']) for key in metrics}
        if any(not math.isfinite(x) or x <= 0 for x in values.values()):
            raise ValueError('invalid candidate timing')
        report['baseline_median_seconds'] = baseline['median_seconds']
        report['candidate_median_seconds'] = values
        report['baseline_to_candidate_ratios'] = {key: baseline['median_seconds'][key]/values[key] for key in metrics}
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('candidate input changed')
        report['status'] = 'bounded_candidate_comparison_completed'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'baseline_to_candidate_ratios')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
