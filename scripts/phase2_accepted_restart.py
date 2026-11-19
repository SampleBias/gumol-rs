#!/usr/bin/env python3
"""Compare accepted-proposal membrane checkpoint splits with retained trajectories."""
import argparse
import json
import math
from pathlib import Path

import phase2
from phase2_ewald_chunk_candidate import maximum_difference
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

CONTROL = RECOVERY / 'constraint-order-membrane-control-20261116-v1'
OLD_SOURCE = Path('/tmp/gumol-phase2-order-candidate-20261116')
PROTOCOL = GATE / 'ACCEPTED_RESTART_PROTOCOL_20261116.md'
LIMITS = {'position_max_abs_nm': 1e-4, 'velocity_max_abs_nm_ps': 0.01,
          'box_max_abs_nm': 1e-8, 'constraint_relative': 1e-4}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    output = parser.parse_args().output.resolve()
    manifest = CONTROL / 'manifest.json'
    if phase2.sha(manifest) != 'f8ab214cb90c026a0a73cf08c1314fd1a78a1600334a5cc981d094550b37fddb':
        raise ValueError('retained candidate manifest differs')
    prior = phase2.load_json(manifest.read_text())
    if prior['status'] != 'bounded_membrane_controls_passed_qualification_open':
        raise ValueError('retained controls did not pass')
    paths = [Path(__file__).resolve(), PROTOCOL, manifest, ROOT / 'Cargo.lock',
             ROOT / 'Cargo.toml', ROOT / 'build.rs', ROOT / 'examples/phase2_npt_restart_validation.rs',
             ROOT / 'target/release/examples/phase2_npt_restart_validation',
             ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_ewald_chunk_candidate.py',
             ROOT / 'scripts/phase2_fresh_membrane_pressure.py']
    for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
        paths.append(ROOT / crate / 'Cargo.toml')
        for path in sorted((ROOT / crate / 'src').rglob('*.rs')):
            old = OLD_SOURCE / path.relative_to(ROOT)
            recorded = prior['input_sha256'].get(str(old))
            if recorded is None or phase2.sha(old) != recorded:
                raise ValueError(f'prior source missing or changed: {old}')
            if path == ROOT / 'gumol-sim/src/md/constraints.rs':
                marker = '#[cfg(test)]'
                comment = '        // HashSet iteration must not choose the SHAKE order or SETTLE hydrogen order.\n'
                current = path.read_text().split(marker, 1)[0].replace(comment, '')
                if current != old.read_text().split(marker, 1)[0]:
                    raise ValueError('candidate constraint implementation differs')
            elif phase2.sha(path) != recorded:
                raise ValueError(f'candidate source differs: {path}')
            paths.append(path)
    tops = {'popc': BASE / 'full-popc-source/popc-pairs-normalized.prmtop',
            'walp': BASE / 'walp-assembly-1/walp23-popc.prmtop'}
    coords = {'popc': POPC / 'reconstructed-v1/100000/frame.inpcrd',
              'walp': BASE / 'walp-refine-5/stage-2.inpcrd'}
    pressure = RECOVERY / 'fresh-membrane-pressure-v1'
    frames = {'popc': pressure / 'popc-pressure-input.json',
              'walp': pressure / 'walp-fresh/state-2010.json'}
    for path in (*tops.values(), *coords.values(), *frames.values()):
        if prior['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'physical input differs: {path}')
        paths.append(path)
    originals = {}
    for kind in ('popc', 'walp'):
        rel = f'{kind}/trajectory-restart/native/capture.json'
        path = CONTROL / rel
        if prior['output_sha256'].get(rel) != phase2.sha(path):
            raise ValueError(f'candidate capture differs: {path}')
        originals[kind] = path
        paths.append(path)
    pins = {str(path): phase2.sha(path) for path in paths}
    output.mkdir(parents=True, exist_ok=False)
    report = {'status': 'failed_or_incomplete', 'scope': 'Eight-step CPU restart engineering control',
              'input_sha256': pins, 'cases': []}
    phase2.write_json(output / 'launch.json', report)
    try:
        for kind, step in (('popc', 1000), ('walp', 2010)):
            prior_capture = phase2.load_json(originals[kind].read_text())
            trials = prior_capture['trials']
            if ([trial['step'] for trial in trials] != list(range(1, 9)) or
                    trials[3]['accepted'] is not True):
                raise ValueError(f'{kind}: missing accepted fourth proposal')
            directory = output / kind
            run([ROOT / 'target/release/examples/phase2_npt_restart_validation', tops[kind],
                 coords[kind], frames[kind], str(step), directory,
                 phase2.sha(pressure / 'manifest.json'), phase2.sha(PROTOCOL), '4'],
                directory, 600, 6 * 1024**3, parse_json=False)
            actual = phase2.load_json((directory / 'capture.json').read_text())
            if (actual['split_step'] != 4 or actual['completed_steps'] != 8 or
                    [x['step'] for x in actual['states']] != list(range(1, 9))):
                raise ValueError(f'{kind}: incomplete capture')
            maxima = dict.fromkeys(LIMITS, 0.0)
            for state, trial in zip(actual['states'], trials):
                if state['constraint_count'] != prior_capture['constraints']:
                    raise ValueError(f'{kind}: constraint count changed')
                error = state['constraint_error']
                if not math.isfinite(error) or error < 0:
                    raise ValueError(f'{kind}: invalid geometry')
                maxima['constraint_relative'] = max(maxima['constraint_relative'], error)
                for key, metric in (('positions_nm', 'position_max_abs_nm'),
                                    ('velocities_nm_ps', 'velocity_max_abs_nm_ps'),
                                    ('box_nm', 'box_max_abs_nm')):
                    maxima[metric] = max(maxima[metric], maximum_difference(state[key], trial['state'][key]))
            case = {'kind': kind, 'split_after_accepted_trial': True, 'maxima': maxima,
                    'passed': all(value <= LIMITS[key] for key, value in maxima.items())}
            report['cases'].append(case)
            phase2.write_json(output / f'{kind}-result.json', case)
            print(json.dumps(case), flush=True)
        if any(not Path(path).is_file() or phase2.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('pinned input changed during run')
        if len(report['cases']) == 2 and all(case['passed'] for case in report['cases']):
            report['status'] = 'bounded_accepted_restart_controls_passed'
    except Exception as error:
        report['failure'] = f'{type(error).__name__}: {error}'
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p)
                               for p in sorted(output.rglob('*')) if p.is_file()}
    phase2.write_json(output / 'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] != 'bounded_accepted_restart_controls_passed')


if __name__ == '__main__':
    raise SystemExit(main())
