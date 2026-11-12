#!/usr/bin/env python3
"""Measure a paired short full-POPC pressure-trial cost on CPU."""
import argparse
import json
import math
from pathlib import Path

import phase2
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

PROTOCOL = GATE/'popc-pressure-cost-protocol-v1.json'
PRESSURE = RECOVERY/'fresh-membrane-pressure-v1'
BINARY = ROOT/'target/release/examples/phase2_membrane_pressure_cost'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    pressure_path, frame = PRESSURE/'manifest.json', PRESSURE/'popc-pressure-input.json'
    if (phase2.sha(pressure_path) != protocol['fresh_pressure_manifest_sha256']
            or phase2.sha(frame) != protocol['input_frame_sha256']):
        raise ValueError('fresh POPC pressure inputs differ')
    pressure = phase2.load_json(pressure_path.read_text())
    if (pressure['status'] != 'fresh_saved_state_pressure_checks_passed'
            or pressure['output_sha256']['popc-pressure-input.json'] != phase2.sha(frame)):
        raise ValueError('fresh POPC pressure check did not pass')
    top, coords = BASE/'full-popc-source/popc-pairs-normalized.prmtop', POPC/'reconstructed-v1/100000/frame.inpcrd'
    for path in (top, coords):
        if pressure['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'POPC ingredient differs: {path}')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'], 'cases': []}
    try:
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                 ROOT/'scripts/phase2_fresh_membrane_pressure.py',
                 ROOT/'examples/phase2_membrane_pressure_cost.rs', ROOT/'Cargo.lock',
                 PROTOCOL, BINARY, pressure_path, frame, top, coords]
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
        pins = phase2.snapshot_sources(list(dict.fromkeys(files)), output)
        report['input_sha256'] = pins
        initial = phase2.load_json(frame.read_text())
        initial_volume = math.prod(initial['box_nm'])
        resources = protocol['resources']
        for mode in protocol['run_order']:
            directory = output/mode
            run([BINARY, top, coords, frame, '1000', directory, mode], directory,
                resources['wall_limit_seconds_per_run'], resources['address_limit_bytes'], parse_json=False)
            capture = phase2.load_json((directory/'capture.json').read_text())
            process = phase2.load_json((directory/'process.json').read_text())
            geometry = phase2.verify_history(directory/'constraints.jsonl', protocol['steps'])
            expected_trials = 2 if mode == 'pressure' else 0
            if (capture['completed_steps'] != protocol['steps'] or capture['trial_count'] != expected_trials
                    or capture['atoms'] != 32512 or capture['constraints'] != 25856
                    or [s['step'] for s in capture['samples']] != [25, 50]
                    or not math.isfinite(capture['loop_wall_seconds']) or capture['loop_wall_seconds'] <= 0):
                raise ValueError(f'{mode} capture is incomplete or settings differ')
            if mode == 'no-pressure' and any(abs(s['volume_nm3']-initial_volume) > 1e-8 for s in capture['samples']):
                raise ValueError('no-pressure volume changed')
            case = {'mode': mode, 'trial_count': capture['trial_count'],
                    'accepted_trials': capture['accepted_trials'], 'geometry': geometry,
                    'loop_wall_seconds': capture['loop_wall_seconds'],
                    'process_wall_seconds': process['wall_seconds'], 'samples': capture['samples']}
            report['cases'].append(case)
            print(json.dumps(case), flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('benchmark inputs changed')
        values = {c['mode']: c for c in report['cases']}
        report['pressure_to_no_trial_loop_ratio'] = values['pressure']['loop_wall_seconds']/values['no-pressure']['loop_wall_seconds']
        report['status'] = 'paired_popc_pressure_cost_completed'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure'),
                      'pressure_to_no_trial_loop_ratio': report.get('pressure_to_no_trial_loop_ratio')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
