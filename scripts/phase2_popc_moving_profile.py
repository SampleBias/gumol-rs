#!/usr/bin/env python3
"""Measure force components on short, actually propagated POPC states."""
import argparse
import json
import math
from pathlib import Path
import statistics

import phase2
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

PROTOCOL = GATE/'popc-moving-profile-v1.json'
PRESSURE = RECOVERY/'fresh-membrane-pressure-v1'
BINARY = ROOT/'target/release/examples/phase2_popc_moving_profile'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    prior, frame = PRESSURE/'manifest.json', PRESSURE/'popc-pressure-input.json'
    if (phase2.sha(prior) != protocol['fresh_pressure_manifest_sha256']
            or phase2.sha(frame) != protocol['input_frame_sha256']):
        raise ValueError('saved pressure input differs from the protocol')
    pressure = phase2.load_json(prior.read_text())
    if (pressure['status'] != 'fresh_saved_state_pressure_checks_passed'
            or pressure['output_sha256']['popc-pressure-input.json'] != phase2.sha(frame)):
        raise ValueError('saved-state pressure prerequisite did not pass')
    top = BASE/'full-popc-source/popc-pairs-normalized.prmtop'
    coords = POPC/'reconstructed-v1/100000/frame.inpcrd'
    for path in (top, coords):
        if pressure['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'POPC ingredient differs: {path}')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'],
              'limitations': protocol['limitations']}
    try:
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                 ROOT/'scripts/phase2_fresh_membrane_pressure.py',
                 ROOT/'examples/phase2_popc_moving_profile.rs', ROOT/'Cargo.lock',
                 PROTOCOL, BINARY, prior, frame, top, coords]
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
        pins = phase2.snapshot_sources(list(dict.fromkeys(files)), output)
        report['input_sha256'] = pins
        worker = output/'worker'
        resources = protocol['resources']
        run([BINARY, top, coords, frame, '1000', worker], worker,
            resources['wall_limit_seconds'], resources['address_limit_bytes'], parse_json=False)
        capture = phase2.load_json((worker/'capture.json').read_text())
        samples = capture['samples']
        geometry = phase2.verify_history(worker/'constraints.jsonl', protocol['steps'])
        if (capture['atoms'] != 32512 or capture['constraints'] != 25856
                or capture['completed_steps'] != protocol['steps']
                or capture['trial_interval'] != protocol['pressure_trial_interval']
                or capture['trial_count'] != 2
                or [s['step'] for s in samples] != list(range(1, protocol['steps']+1))):
            raise ValueError('dynamics capture is incomplete')
        metrics = ('propagate_seconds', 'constraint_output_seconds', 'cold_reciprocal_seconds',
                   'coulomb_after_reciprocal_seconds', 'non_coulomb_seconds')
        for sample in samples:
            if any(not math.isfinite(sample[k]) or sample[k] <= 0 for k in metrics):
                raise ValueError('invalid timing')
            error = sample['force_component_sum_error_kj_mol_nm']
            if not math.isfinite(error) or error > protocol['component_sum_absolute_kj_mol_nm']:
                raise ValueError('force component reconstruction failed')
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('profile input changed')
        report['geometry'] = geometry
        report['accepted_trials'] = capture['accepted_trials']
        report['samples'] = samples
        report['median_seconds'] = {key: statistics.median(s[key] for s in samples) for key in metrics}
        report['status'] = 'moving_state_profile_completed'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'median_seconds')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
