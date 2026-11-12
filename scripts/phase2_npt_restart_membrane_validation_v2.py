#!/usr/bin/env python3
"""Compare a split experimental checkpoint with retained membrane controls."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import phase2
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

PROTOCOL = GATE/'npt-restart-membrane-validation-v2.json'
PATCH = GATE/'npt-restart-candidate-v2.patch'
NATIVE = RECOVERY/'matched-membrane-native-v1'
PRESSURE = RECOVERY/'fresh-membrane-pressure-v1'
SOURCE = RECOVERY/'npt-restart-candidate-v2'
EXAMPLE = SOURCE/'examples/phase2_npt_restart_validation.rs'
BINARY = SOURCE/'target/release/examples/phase2_npt_restart_validation'
CHANGED = ('gumol-sim/src/md/integrators.rs', 'gumol-sim/src/md/mod.rs',
           'gumol-sim/src/md/molecular_dynamics.rs', 'gumol-sim/src/md/monte_carlo_barostat.rs',
           'gumol-sim/src/output/constraints.rs', 'gumol-sim/src/output/mod.rs',
           'gumol-sim/src/propagator.rs', 'gumol-sim/src/recovery.rs', 'gumol-sim/src/simulations.rs',
           'examples/phase2_npt_restart_validation.rs')


def verify_patch():
    parts = []
    for name in CHANGED:
        original = ROOT/name
        old = str(original) if original.exists() else '/dev/null'
        before = 'a/'+name if original.exists() else '/dev/null'
        result = subprocess.run(['diff', '-u', '--label', before, '--label', 'b/'+name,
                                 old, str(SOURCE/name)], capture_output=True, check=False)
        if result.returncode != 1:
            raise ValueError(f'candidate patch differs: {name}')
        parts.append(result.stdout)
    if hashlib.sha256(b''.join(parts)).hexdigest() != phase2.sha(PATCH):
        raise ValueError('candidate sources do not match recorded patch')
    for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
        for path in (SOURCE/crate/'src').rglob('*.rs'):
            name = str(path.relative_to(SOURCE))
            if name not in CHANGED and phase2.sha(path) != phase2.sha(ROOT/name):
                raise ValueError(f'unrecorded source change: {name}')


def maximum_difference(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('invalid comparison values')
    return float(np.max(np.abs(a-b)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    checks = [(NATIVE/'manifest.json', 'baseline_native_manifest_sha256'),
              (PRESSURE/'manifest.json', 'fresh_pressure_manifest_sha256'),
              (PATCH, 'candidate_patch_sha256'), (EXAMPLE, 'example_sha256'), (BINARY, 'binary_sha256')]
    for path, key in checks:
        if phase2.sha(path) != protocol[key]:
            raise ValueError(f'input differs from protocol: {path}')
    verify_patch()
    native = phase2.load_json((NATIVE/'manifest.json').read_text())
    pressure = phase2.load_json((PRESSURE/'manifest.json').read_text())
    if (native['status'] != 'native_trajectories_and_schedules_captured'
            or pressure['status'] != 'fresh_saved_state_pressure_checks_passed'):
        raise ValueError('native prerequisites did not pass')
    tops = {'popc': BASE/'full-popc-source/popc-pairs-normalized.prmtop',
            'walp': BASE/'walp-assembly-1/walp23-popc.prmtop'}
    coords = {'popc': POPC/'reconstructed-v1/100000/frame.inpcrd',
              'walp': BASE/'walp-refine-5/stage-2.inpcrd'}
    frames = {'popc': PRESSURE/'popc-pressure-input.json', 'walp': PRESSURE/'walp-fresh/state-2010.json'}
    originals = {name: NATIVE/name/'native/capture.json' for name in protocol['cases']}
    for path in (*tops.values(), *coords.values(), *frames.values()):
        if native['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'physical input differs: {path}')
    for path in originals.values():
        if native['output_sha256'].get(str(path.relative_to(NATIVE))) != phase2.sha(path):
            raise ValueError(f'original trajectory differs: {path}')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'],
              'limitations': protocol['limitations'], 'cases': []}
    try:
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py', ROOT/'scripts/phase2_fresh_membrane_pressure.py',
                 PROTOCOL, *[path for path, _ in checks], *tops.values(), *coords.values(), *frames.values(),
                 *originals.values(), SOURCE/'Cargo.lock']
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((SOURCE/crate/'src').rglob('*.rs')))
        pins = phase2.snapshot_sources(list(dict.fromkeys(files)), output)
        report['input_sha256'] = pins
        for name, start in (('popc', 1000), ('walp', 2010)):
            previous = phase2.load_json(originals[name].read_text())
            trials = previous['trials']
            if (len(trials) != protocol['steps'] or trials[protocol['split_after_step']-1]['accepted']):
                raise ValueError(f'{name} retained baseline does not contain the required rejected split')
            directory = output/name
            resources = protocol['resources']
            run([BINARY, tops[name], coords[name], frames[name], str(start), directory,
                 phase2.sha(PRESSURE/'manifest.json'), phase2.sha(PROTOCOL)], directory,
                resources['wall_limit_seconds_per_case'], resources['address_limit_bytes'], parse_json=False)
            capture = phase2.load_json((directory/'capture.json').read_text())
            if (capture['split_step'] != protocol['split_after_step'] or capture['completed_steps'] != protocol['steps']
                    or [state['step'] for state in capture['states']] != list(range(1, protocol['steps']+1))):
                raise ValueError(f'{name} checkpoint continuation is incomplete')
            maxima = {'position_max_abs_nm': 0., 'velocity_max_abs_nm_ps': 0., 'box_max_abs_nm': 0.,
                      'constraint_relative': 0.}
            for actual, trial in zip(capture['states'], trials):
                expected = trial['state']
                for key, metric in (('positions_nm', 'position_max_abs_nm'),
                                    ('velocities_nm_ps', 'velocity_max_abs_nm_ps'), ('box_nm', 'box_max_abs_nm')):
                    maxima[metric] = max(maxima[metric], maximum_difference(actual[key], expected[key]))
                maxima['constraint_relative'] = max(maxima['constraint_relative'], actual['constraint_error'])
                if actual['constraint_count'] != previous['constraints']:
                    raise ValueError(f'{name} constraint count differs')
            passed = all(value <= protocol['limits'][key] for key, value in maxima.items())
            report['cases'].append({'name': name, 'split_after_rejected_trial': True,
                                    'maxima': maxima, 'passed': passed})
            print(json.dumps(report['cases'][-1]), flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('validation input changed')
        verify_patch()
        report['status'] = 'split_checkpoint_controls_passed' if all(c['passed'] for c in report['cases']) else 'split_checkpoint_controls_unresolved'
    except Exception as error:
        report['failure'] = str(error)
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                               if p.is_file() and 'sources' not in p.relative_to(output).parts}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
