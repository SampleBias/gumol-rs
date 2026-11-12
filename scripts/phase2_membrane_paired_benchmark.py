#!/usr/bin/env python3
"""Run order-balanced short CPU membrane timing on two pinned executables."""
import argparse
import json
import math
from pathlib import Path
import statistics

import phase2
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

PROTOCOL = GATE/'membrane-paired-benchmark-v1.json'
NATIVE = RECOVERY/'matched-membrane-native-v1'
PRESSURE = RECOVERY/'fresh-membrane-pressure-v1'
CANDIDATE = RECOVERY/'ewald-chunk-candidate-v1'
SOURCE = CANDIDATE/'source'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    binaries = {'baseline': ROOT/'target/release/examples/phase2_membrane_pair_benchmark',
                'candidate': SOURCE/'target/release/examples/phase2_membrane_pair_benchmark'}
    checks = [(NATIVE/'manifest.json', 'baseline_native_manifest_sha256'),
              (CANDIDATE/'assessment/manifest.json', 'candidate_assessment_sha256'),
              (binaries['baseline'], 'baseline_binary_sha256'),
              (binaries['candidate'], 'candidate_binary_sha256'),
              (ROOT/'examples/phase2_membrane_pair_benchmark.rs', 'example_sha256'),
              (SOURCE/'examples/phase2_membrane_pair_benchmark.rs', 'example_sha256'),
              (ROOT/'gumol-core/src/energy/global/ewald.rs', 'baseline_ewald_sha256'),
              (SOURCE/'gumol-core/src/energy/global/ewald.rs', 'candidate_ewald_sha256')]
    for path, key in checks:
        if phase2.sha(path) != protocol[key]:
            raise ValueError(f'predeclared benchmark ingredient differs: {path}')
    native = phase2.load_json((NATIVE/'manifest.json').read_text())
    candidate = phase2.load_json((CANDIDATE/'assessment/manifest.json').read_text())
    if (native['status'] != 'native_trajectories_and_schedules_captured'
            or candidate['status'] != 'bounded_candidate_comparison_completed'):
        raise ValueError('benchmark prerequisites did not complete')
    tops = {'popc': BASE/'full-popc-source/popc-pairs-normalized.prmtop',
            'walp': BASE/'walp-assembly-1/walp23-popc.prmtop'}
    coords = {'popc': POPC/'reconstructed-v1/100000/frame.inpcrd',
              'walp': BASE/'walp-refine-5/stage-2.inpcrd'}
    frames = {'popc': PRESSURE/'popc-pressure-input.json', 'walp': PRESSURE/'walp-fresh/state-2010.json'}
    for path in (*tops.values(), *coords.values(), *frames.values()):
        if native['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'physical input differs from checked trajectories: {path}')
    for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
        for path in (SOURCE/crate/'src').rglob('*.rs'):
            if path == SOURCE/'gumol-core/src/energy/global/ewald.rs':
                continue
            if phase2.sha(path) != phase2.sha(ROOT/path.relative_to(SOURCE)):
                raise ValueError(f'unrelated source difference: {path}')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'],
              'limitations': protocol['limitations'], 'cases': [], 'comparison_failures': []}
    try:
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py', ROOT/'scripts/phase2_fresh_membrane_pressure.py',
                 PROTOCOL, *[path for path, _ in checks], *tops.values(), *coords.values(), *frames.values()]
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
        pins = phase2.snapshot_sources(list(dict.fromkeys(files)), output)
        report['input_sha256'] = pins
        resources = protocol['resources']
        for name, start in (('popc', 1000), ('walp', 2010)):
            group = []
            for index, variant in enumerate(protocol['orders'][name], 1):
                directory = output/f'{name}-{index}-{variant}'
                run([binaries[variant], tops[name], coords[name], frames[name], str(start), directory],
                    directory, resources['wall_limit_seconds_per_case'], resources['address_limit_bytes'],
                    parse_json=False)
                capture = phase2.load_json((directory/'capture.json').read_text())
                geometry = phase2.verify_history(directory/'constraints.jsonl', protocol['steps_per_case'])
                if (capture['completed_steps'] != protocol['steps_per_case']
                        or capture['trial_interval'] != protocol['trial_interval_steps']
                        or capture['trial_count'] != 2 or len(capture['decisions']) != 2
                        or len(capture['samples']) != 1 or len(capture['step_seconds']) != protocol['steps_per_case']
                        or not math.isfinite(capture['loop_wall_seconds']) or capture['loop_wall_seconds'] <= 0):
                    raise ValueError(f'incomplete benchmark: {directory.name}')
                row = {'system': name, 'order': index, 'variant': variant,
                       'loop_wall_seconds': capture['loop_wall_seconds'],
                       'process_wall_seconds': phase2.load_json((directory/'process.json').read_text())['wall_seconds'],
                       'decisions': capture['decisions'], 'sample': capture['samples'][0], 'geometry': geometry}
                report['cases'].append(row)
                group.append(row)
                print(json.dumps(row), flush=True)
            reference = next(row for row in group if row['variant'] == 'baseline')
            for row in group:
                a, b = row['sample'], reference['sample']
                limits = protocol['limits']
                if (row['decisions'] != reference['decisions']
                        or abs(a['temperature_k']-b['temperature_k']) > limits['temperature_abs_k']
                        or abs(a['volume_nm3']-b['volume_nm3']) > limits['volume_abs_nm3']
                        or abs(a['potential_kj_mol']-b['potential_kj_mol']) > limits['energy_abs_kj_mol']
                            + limits['energy_relative']*abs(b['potential_kj_mol'])):
                    report['comparison_failures'].append(f'{name} {row["order"]} {row["variant"]}')
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('benchmark input changed')
        report['mean_loop_seconds'] = {name: {variant: statistics.mean(
            row['loop_wall_seconds'] for row in report['cases'] if row['system'] == name and row['variant'] == variant)
            for variant in ('baseline', 'candidate')} for name in protocol['orders']}
        report['baseline_to_candidate_loop_ratios'] = {
            name: values['baseline']/values['candidate'] for name, values in report['mean_loop_seconds'].items()}
        report['status'] = 'completed' if not report['comparison_failures'] else 'comparison_unresolved'
    except Exception as error:
        report['failure'] = str(error)
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                               if p.is_file() and 'sources' not in p.relative_to(output).parts}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'baseline_to_candidate_loop_ratios')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
