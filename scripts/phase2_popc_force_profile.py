#!/usr/bin/env python3
"""Profile fixed-state POPC components; this is not dynamics throughput."""
import argparse
import json
import math
from pathlib import Path
import statistics

import phase2
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

PROTOCOL = GATE/'popc-force-cost-profile-v1.json'
PRESSURE = RECOVERY/'fresh-membrane-pressure-v1'
BINARY = ROOT/'target/release/examples/phase2_popc_force_profile'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    pressure_path, frame = PRESSURE/'manifest.json', PRESSURE/'popc/capture.json'
    if (phase2.sha(pressure_path) != protocol['fresh_pressure_manifest_sha256']
            or phase2.sha(frame) != protocol['popc_capture_sha256']):
        raise ValueError('fresh POPC inputs differ from the predeclared protocol')
    pressure = phase2.load_json(pressure_path.read_text())
    if (pressure['status'] != 'fresh_saved_state_pressure_checks_passed'
            or pressure['output_sha256']['popc/capture.json'] != phase2.sha(frame)):
        raise ValueError('fresh POPC pressure check did not pass')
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
                 ROOT/'examples/phase2_popc_force_profile.rs', ROOT/'Cargo.lock',
                 PROTOCOL, BINARY, pressure_path, frame, top, coords]
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
        pins = phase2.snapshot_sources(list(dict.fromkeys(files)), output)
        report['input_sha256'] = pins
        resources = protocol['resources']
        worker = output/'worker'
        run([BINARY, top, coords, frame, worker], worker,
            resources['wall_limit_seconds'], resources['address_limit_bytes'], parse_json=False)
        capture = phase2.load_json((worker/'capture.json').read_text())
        samples = capture['samples']
        if (capture['atoms'] != 32512 or capture['warmup_full_force_calls'] != 1
                or [s['iteration'] for s in samples] != [1, 2, 3]):
            raise ValueError('profile capture is incomplete')
        metrics = ('full_force_seconds', 'non_coulomb_force_seconds', 'full_coulomb_force_seconds',
                   'reciprocal_force_seconds', 'potential_energy_seconds', 'constraint_inspection_seconds')
        for sample in samples:
            if any(not math.isfinite(sample[k]) or sample[k] <= 0 for k in metrics):
                raise ValueError('invalid timing')
            for key, tolerance in (('max_captured_force_error_kj_mol_nm', protocol['force_component_absolute_kj_mol_nm']),
                                   ('max_component_sum_error_kj_mol_nm', protocol['component_sum_absolute_kj_mol_nm']),
                                   ('maximum_relative_constraint_error', protocol['geometry_relative'])):
                if not math.isfinite(sample[key]) or sample[key] > tolerance:
                    raise ValueError(f'validation failed: {key}')
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('profile input changed during measurement')
        report['median_seconds'] = {key: statistics.median(s[key] for s in samples) for key in metrics}
        report['samples'] = samples
        report['neighbor_pairs'] = capture['neighbor_pairs']
        report['status'] = 'fixed_state_profile_completed'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'median_seconds')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
