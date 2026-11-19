#!/usr/bin/env python3
"""Bounded candidate membrane conditional-trial and restart checks."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
import openmm
from openmm import app

import phase2
import phase2_ewald_chunk_candidate as compare
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

PROTOCOL = GATE/'CONSTRAINT_ORDER_MEMBRANE_CONTROL_20261116.md'
CONDITIONAL = GATE/'fresh-membrane-pressure-control-v1.json'
TRAJECTORY = GATE/'ewald-chunk-candidate-v1.json'
RESTART = GATE/'npt-restart-membrane-validation-v2.json'
PRESSURE = RECOVERY/'fresh-membrane-pressure-v1'
NATIVE = RECOVERY/'matched-membrane-native-v1'


def conditional_case(kind, directory, binary, top, coords, frame, step, protocol):
    limits, resources = protocol['criteria'], protocol['resources']
    directory.mkdir()
    native = directory/'native'
    run([binary, top, coords, frame, str(step), native], native,
        resources['wall_limit_seconds_per_native'], resources['address_limit_bytes'], parse_json=False)
    capture = phase2.load_json((native/'capture.json').read_text())
    if (capture['completed_steps'] != 8 or len(capture['trials']) != 8
            or [x['step'] for x in capture['trials']] != list(range(1, 9))):
        raise ValueError('incomplete conditional candidate trials')
    geometry = phase2.verify_history(native/'constraints.jsonl', 8)
    refs = {}
    for level in ('coarse', 'fine'):
        ref_dir = directory/level
        refs[level] = run([sys.executable, ROOT/'scripts/phase2_membrane_reference.py',
                           '--kind', kind, '--output', ref_dir, '--worker', level,
                           '--reference-mesh-followup'], ref_dir,
                          resources['wall_limit_seconds_per_reference'], resources['address_limit_bytes'])
    checks = refs['fine']['checks']
    if len(checks) != 8 or len(refs['coarse']['checks']) != 8:
        raise ValueError('incomplete reference checks')
    convergence = []
    for coarse, fine in zip(refs['coarse']['checks'], checks):
        if coarse['step'] != fine['step']:
            raise ValueError('reference step order differs')
        cf = np.load(directory/'coarse'/f"force-{coarse['step']}.npz")['forces']
        ff = np.load(directory/'fine'/f"force-{fine['step']}.npz")['forces']
        if cf.shape != ff.shape or not np.isfinite(cf).all() or not np.isfinite(ff).all():
            raise ValueError('reference force shapes differ or values are nonfinite')
        failures = int(np.sum(np.abs(cf-ff) > limits['mesh_force_absolute_kj_mol_nm']
                              + limits['mesh_force_relative']*np.abs(ff)))
        error = abs(coarse['energy_change']-fine['energy_change'])
        limit = limits['mesh_energy_absolute_kj_mol']+limits['mesh_energy_relative']*abs(fine['energy_change'])
        if not math.isfinite(error) or not math.isfinite(limit):
            raise ValueError('nonfinite reference energy comparison')
        convergence.append({'step': fine['step'], 'force_failures': failures,
                            'energy_change_error': error, 'energy_change_limit': limit})
    numerical = all(c['force_failures'] == 0 and c['energy_change_error'] <= c['energy_change_limit']
                    and c['cost_error'] <= limits['cost_absolute'] and c['decision_matches'] for c in checks)
    numerical = numerical and all(c['force_failures'] == 0 and c['energy_change_error'] <= c['energy_change_limit']
                                  for c in convergence)
    coverage = 0 < refs['fine']['accepted'] < 8 and refs['fine']['proposal_axes'] == ['lateral', 'normal']
    return {'geometry': geometry, 'reference': refs['fine'], 'reference_convergence': convergence,
            'numerical_checks_passed': numerical, 'coverage_passed': coverage,
            'passed': bool(numerical and coverage)}


def trajectory_restart(kind, directory, binaries, top, coords, frame, step, baseline, trial_limits, restart_protocol):
    directory.mkdir()
    resources = restart_protocol['resources']
    native = directory/'native'
    run([binaries['trajectory'], top, coords, frame, str(step), native], native,
        resources['wall_limit_seconds_per_case'], resources['address_limit_bytes'], parse_json=False)
    geometry = phase2.verify_history(native/'constraints.jsonl', 8)
    current = phase2.load_json((native/'capture.json').read_text())
    old = phase2.load_json(baseline.read_text())
    result = {'geometry': geometry}
    try:
        result['historical_comparison'] = {'passed': True, **compare.compare_capture(current, old, trial_limits)}
    except Exception as error:
        result['historical_comparison'] = {'passed': False, 'failure': f'{type(error).__name__}: {error}'}
    trials = current['trials']
    if len(trials) != 8 or trials[4]['accepted']:
        raise ValueError('candidate lacks the required rejected fifth proposal')
    restart = directory/'restart'
    run([binaries['restart'], top, coords, frame, str(step), restart,
         phase2.sha(PRESSURE/'manifest.json'), phase2.sha(PROTOCOL)], restart,
        resources['wall_limit_seconds_per_case'], resources['address_limit_bytes'], parse_json=False)
    capture = phase2.load_json((restart/'capture.json').read_text())
    if (capture['split_step'] != 5 or capture['completed_steps'] != 8
            or [s['step'] for s in capture['states']] != list(range(1, 9))):
        raise ValueError('candidate split trajectory incomplete')
    maxima = {'position_max_abs_nm': 0., 'velocity_max_abs_nm_ps': 0.,
              'box_max_abs_nm': 0., 'constraint_relative': 0.}
    for actual, trial in zip(capture['states'], trials):
        if actual['constraint_count'] != current['constraints']:
            raise ValueError('candidate restart constraint count differs')
        for key, metric in (('positions_nm', 'position_max_abs_nm'),
                            ('velocities_nm_ps', 'velocity_max_abs_nm_ps'), ('box_nm', 'box_max_abs_nm')):
            maxima[metric] = max(maxima[metric], compare.maximum_difference(actual[key], trial['state'][key]))
        error = actual['constraint_error']
        if not math.isfinite(error) or error < 0:
            raise ValueError('candidate restart constraint error invalid')
        maxima['constraint_relative'] = max(maxima['constraint_relative'], error)
    result['restart'] = {'maxima': maxima, 'split_after_rejected_trial': True,
                         'passed': all(v <= restart_protocol['limits'][k] for k, v in maxima.items())}
    result['passed'] = bool(result['historical_comparison']['passed'] and result['restart']['passed'])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate-root', required=True, type=Path)
    parser.add_argument('--candidate-target', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    source, target, output = args.candidate_root.resolve(), args.candidate_target.resolve(), args.output.resolve()
    candidate = source/'gumol-sim/src/md/constraints.rs'
    if phase2.sha(candidate) != 'a264ee7fd1680fb873f51b4ae107ae89ba085fb0051e1ab675248243ac81b40f':
        raise ValueError('ordering candidate source differs')
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        for path in sorted((ROOT/crate/'src').rglob('*.rs')):
            if path.relative_to(ROOT) != Path('gumol-sim/src/md/constraints.rs') and phase2.sha(path) != phase2.sha(source/path.relative_to(ROOT)):
                raise ValueError(f'unexpected candidate source difference: {path}')
    binary_names = {'conditional': 'phase2_fresh_membrane_trials',
                    'trajectory': 'phase2_matched_membrane_trajectory',
                    'restart': 'phase2_npt_restart_validation'}
    binaries = {k: target/'release/examples'/name for k, name in binary_names.items()}
    for name in binary_names.values():
        if phase2.sha(ROOT/'examples'/f'{name}.rs') != phase2.sha(source/'examples'/f'{name}.rs'):
            raise ValueError(f'candidate example source differs: {name}')
    conditional = phase2.load_json(CONDITIONAL.read_text())
    trajectory = phase2.load_json(TRAJECTORY.read_text())
    restart = phase2.load_json(RESTART.read_text())
    original = phase2.load_json((GATE/'membrane-trial-reference-protocol-v1.json').read_text())
    mesh = phase2.load_json((GATE/'membrane-trial-reference-mesh-followup-v1.json').read_text())
    old_limits = original['criteria']
    expected_limits = {
        'force_absolute_kj_mol_nm': old_limits['native_force']['absolute'],
        'force_relative': old_limits['native_force']['relative'],
        'energy_absolute_kj_mol': old_limits['energy_change']['absolute'],
        'energy_relative': old_limits['energy_change']['relative'],
        'cost_absolute': old_limits['dimensionless_cost'],
        'mesh_force_absolute_kj_mol_nm': old_limits['reference_force']['absolute'],
        'mesh_force_relative': old_limits['reference_force']['relative'],
        'mesh_energy_absolute_kj_mol': old_limits['reference_energy_change']['absolute'],
        'mesh_energy_relative': old_limits['reference_energy_change']['relative'],
        'constraint_relative': old_limits['geometry'],
    }
    if conditional['criteria'] != expected_limits or conditional['reference_grids'] != mesh['reference_grids']:
        raise ValueError('candidate conditional criteria or meshes differ from the frozen original')
    if (phase2.sha(NATIVE/'manifest.json') != restart['baseline_native_manifest_sha256']
            or phase2.sha(PRESSURE/'manifest.json') != restart['fresh_pressure_manifest_sha256']):
        raise ValueError('retained membrane reference manifest differs')
    native = phase2.load_json((NATIVE/'manifest.json').read_text())
    pressure = phase2.load_json((PRESSURE/'manifest.json').read_text())
    if native['status'] != 'native_trajectories_and_schedules_captured' or pressure['status'] != 'fresh_saved_state_pressure_checks_passed':
        raise ValueError('retained prerequisites did not pass')
    frames = {'popc': PRESSURE/'popc-pressure-input.json', 'walp': PRESSURE/'walp-fresh/state-2010.json'}
    tops = {'popc': BASE/'full-popc-source/popc-pairs-normalized.prmtop', 'walp': BASE/'walp-assembly-1/walp23-popc.prmtop'}
    coords = {'popc': POPC/'reconstructed-v1/100000/frame.inpcrd', 'walp': BASE/'walp-refine-5/stage-2.inpcrd'}
    baseline = {name: NATIVE/name/'native/capture.json' for name in ('popc', 'walp')}
    previous_control = RECOVERY/'fresh-membrane-pressure-control-v1/manifest.json'
    prior_control = phase2.load_json(previous_control.read_text())
    if prior_control['status'] != 'conditional_pressure_control_checks_passed':
        raise ValueError('prior independent conditional reference did not pass')
    reference_inputs = [ROOT/'scripts/phase2_membrane_reference.py', ROOT/'scripts/phase2_geometry.py',
                        BASE/'walp-assembly-1/mapping.json',
                        ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb',
                        Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml']
    for path in reference_inputs:
        if prior_control['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'independent reference input differs: {path}')
    for path in (*tops.values(), *coords.values(), *frames.values()):
        if native['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'physical input differs: {path}')
    for path in baseline.values():
        if native['output_sha256'].get(str(path.relative_to(NATIVE))) != phase2.sha(path):
            raise ValueError(f'historical capture differs: {path}')
    files = [Path(__file__).resolve(), Path(phase2.__file__).resolve(), Path(compare.__file__).resolve(),
             ROOT/'scripts/phase2_fresh_membrane_pressure.py', ROOT/'scripts/phase2_membrane_reference.py',
             ROOT/'scripts/phase2_geometry.py', PROTOCOL, CONDITIONAL, TRAJECTORY, RESTART,
             GATE/'membrane-trial-reference-protocol-v1.json', GATE/'membrane-trial-reference-mesh-followup-v1.json',
             NATIVE/'manifest.json', PRESSURE/'manifest.json', previous_control, source/'Cargo.lock',
             *reference_inputs,
             *binaries.values(), *frames.values(), *tops.values(), *coords.values(), *baseline.values()]
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        files.extend(sorted((source/crate/'src').rglob('*.rs')))
    files.extend(source/'examples'/f'{name}.rs' for name in binary_names.values())
    pins = {str(p): phase2.sha(p) for p in files}
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed_or_incomplete', 'input_sha256': pins,
              'numpy_version': np.__version__, 'openmm_version': openmm.version.version,
              'scope': 'Short full-membrane controls; not equilibration, long restart, or ensemble acceptance.',
              'cases': []}
    for kind, step in (('popc', 1000), ('walp', 2010)):
        directory = output/kind
        directory.mkdir()
        case = {'kind': kind, 'conditional': {'passed': False}, 'trajectory_restart': {'passed': False}}
        try:
            case['conditional'] = conditional_case(kind, directory/'conditional', binaries['conditional'],
                                                   tops[kind], coords[kind], frames[kind], step, conditional)
        except Exception as error:
            case['conditional']['failure'] = f'{type(error).__name__}: {error}'
        print(json.dumps({'kind': kind, 'stage': 'conditional', 'passed': case['conditional']['passed'],
                          'failure': case['conditional'].get('failure')}), flush=True)
        try:
            case['trajectory_restart'] = trajectory_restart(kind, directory/'trajectory-restart', binaries,
                                                            tops[kind], coords[kind], frames[kind], step,
                                                            baseline[kind], trajectory['limits'], restart)
        except Exception as error:
            case['trajectory_restart']['failure'] = f'{type(error).__name__}: {error}'
        report['cases'].append(case)
        phase2.write_json(directory/'result.json', case)
        print(json.dumps({'kind': kind, 'stage': 'trajectory_restart', 'passed': case['trajectory_restart']['passed'],
                          'failure': case['trajectory_restart'].get('failure')}), flush=True)
    if any(not Path(path).is_file() or phase2.sha(Path(path)) != digest for path, digest in pins.items()):
        report['failure'] = 'pinned input changed during comparisons'
    elif all(c['conditional']['passed'] and c['trajectory_restart']['passed'] for c in report['cases']):
        report['status'] = 'bounded_membrane_controls_passed_qualification_open'
    else:
        report['status'] = 'bounded_membrane_controls_failed_or_incomplete'
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in sorted(output.rglob('*')) if p.is_file()}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] != 'bounded_membrane_controls_passed_qualification_open')


if __name__ == '__main__':
    raise SystemExit(main())
