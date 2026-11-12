#!/usr/bin/env python3
"""Capture two bounded native pressure trajectories and their replay schedules."""
import argparse
import json
from pathlib import Path

import phase2
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

PROTOCOL = GATE/'matched-membrane-pressure-trajectory-v1.json'
PRESSURE = RECOVERY/'fresh-membrane-pressure-v1'
CONTROL = RECOVERY/'fresh-membrane-pressure-control-v1'
BINARY = ROOT/'target/release/examples/phase2_matched_membrane_trajectory'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    pressure_path, control_path = PRESSURE/'manifest.json', CONTROL/'manifest.json'
    if (phase2.sha(pressure_path) != protocol['fresh_pressure_manifest_sha256']
            or phase2.sha(control_path) != protocol['conditional_control_manifest_sha256']):
        raise ValueError('pressure prerequisites differ')
    pressure, control = (phase2.load_json(p.read_text()) for p in (pressure_path, control_path))
    if (pressure['status'] != 'fresh_saved_state_pressure_checks_passed'
            or control['status'] != 'conditional_pressure_control_checks_passed'):
        raise ValueError('pressure prerequisites did not pass')
    frames = {'popc': PRESSURE/'popc-pressure-input.json', 'walp': PRESSURE/'walp-fresh/state-2010.json'}
    tops = {'popc': BASE/'full-popc-source/popc-pairs-normalized.prmtop',
            'walp': BASE/'walp-assembly-1/walp23-popc.prmtop'}
    coords = {'popc': POPC/'reconstructed-v1/100000/frame.inpcrd',
              'walp': BASE/'walp-refine-5/stage-2.inpcrd'}
    for path in frames.values():
        if pressure['output_sha256'].get(str(path.relative_to(PRESSURE))) != phase2.sha(path):
            raise ValueError(f'fresh frame differs: {path}')
    for path in (*tops.values(), *coords.values()):
        if pressure['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'input ingredient differs: {path}')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'], 'cases': []}
    try:
        from openmm import app
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                 ROOT/'scripts/phase2_fresh_membrane_pressure.py',
                 ROOT/'examples/phase2_matched_membrane_trajectory.rs', ROOT/'Cargo.lock',
                 PROTOCOL, pressure_path, control_path, BINARY, *frames.values(), *tops.values(),
                 *coords.values(), BASE/'walp-assembly-1/mapping.json',
                 ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb',
                 Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml']
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
        pins = phase2.snapshot_sources(list(dict.fromkeys(files)), output)
        report['input_sha256'] = pins
        resources = protocol['resources']
        for kind, step in (('popc', 1000), ('walp', 2010)):
            native = output/kind/'native'
            native.parent.mkdir()
            run([BINARY, tops[kind], coords[kind], frames[kind], str(step), native], native,
                resources['wall_limit_seconds_per_native'], resources['address_limit_bytes'], parse_json=False)
            data = phase2.load_json((native/'capture.json').read_text())
            if (data['completed_steps'] != protocol['steps'] or len(data['trials']) != protocol['steps']
                    or [row['step'] for row in data['trials']] != list(range(1, protocol['steps']+1))):
                raise ValueError('incomplete native trajectory')
            geometry = phase2.verify_history(native/'constraints.jsonl', protocol['steps'])
            row = {'kind': kind, 'geometry': geometry, 'accepted': sum(t['accepted'] for t in data['trials']),
                   'capture_sha256': phase2.sha(native/'capture.json')}
            report['cases'].append(row)
            print(json.dumps(row), flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('capture inputs changed')
        report['status'] = 'native_trajectories_and_schedules_captured'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
