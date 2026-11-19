#!/usr/bin/env python3
"""Compare bounded membrane timings for matched constraint-order builds."""
import argparse
import json
import math
import os
from pathlib import Path
import platform
import statistics

import phase2
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

CANDIDATE = RECOVERY / 'ewald-order-benchmark-candidate-20261116-v1'
OLD = RECOVERY / 'ewald-chunk-candidate-v1/source'
CONTROL = RECOVERY / 'constraint-order-membrane-control-20261116-v1'
PROTOCOL = GATE / 'EWALD_ORDER_PAIRED_PROTOCOL_20261116.md'
EWALD = Path('gumol-core/src/energy/global/ewald.rs')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    output = parser.parse_args().output.resolve()
    prior_file = CONTROL / 'manifest.json'
    if phase2.sha(prior_file) != 'f8ab214cb90c026a0a73cf08c1314fd1a78a1600334a5cc981d094550b37fddb':
        raise ValueError('retained candidate control manifest differs')
    prior = phase2.load_json(prior_file.read_text())
    if prior['status'] != 'bounded_membrane_controls_passed_qualification_open':
        raise ValueError('retained candidate control did not pass')
    paths = [Path(__file__).resolve(), PROTOCOL, prior_file, ROOT / 'Cargo.toml', ROOT / 'Cargo.lock',
             ROOT / 'build.rs', ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_fresh_membrane_pressure.py']
    for relative in ('Cargo.toml', 'Cargo.lock', 'build.rs', 'examples/phase2_membrane_pair_benchmark.rs'):
        if phase2.sha(ROOT / relative) != phase2.sha(CANDIDATE / relative):
            raise ValueError(f'build input differs: {relative}')
        paths += [ROOT / relative, CANDIDATE / relative]
    for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
        paths += [ROOT / crate / 'Cargo.toml', CANDIDATE / crate / 'Cargo.toml']
        if phase2.sha(paths[-2]) != phase2.sha(paths[-1]):
            raise ValueError(f'{crate} manifest differs')
        current = {p.relative_to(ROOT) for p in (ROOT / crate / 'src').rglob('*.rs')}
        other = {p.relative_to(CANDIDATE) for p in (CANDIDATE / crate / 'src').rglob('*.rs')}
        if current != other:
            raise ValueError(f'{crate} source inventory differs')
        for rel in sorted(current):
            a, b = ROOT / rel, CANDIDATE / rel
            expected = OLD / rel if rel == EWALD else a
            if phase2.sha(b) != phase2.sha(expected):
                raise ValueError(f'unexpected source difference: {rel}')
            paths += [a, b]
    binaries = {name: root / 'target/release/examples/phase2_membrane_pair_benchmark'
                for name, root in (('baseline', ROOT), ('candidate', CANDIDATE))}
    paths += list(binaries.values())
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
    pins = {str(path): phase2.sha(path) for path in paths}
    output.mkdir(parents=True, exist_ok=False)
    report = {'status': 'failed_or_incomplete', 'input_sha256': pins, 'cases': [],
              'host': {'platform': platform.platform(), 'cpu_count': os.cpu_count()},
              'scope': 'Eight-step local engineering timings; not sustained production throughput.'}
    phase2.write_json(output / 'launch.json', report)
    try:
        for kind, step, order in (('popc', 1000, ('baseline', 'candidate', 'candidate', 'baseline')),
                                  ('walp', 2010, ('candidate', 'baseline', 'baseline', 'candidate'))):
            group = []
            for index, variant in enumerate(order, 1):
                directory = output / f'{kind}-{index}-{variant}'
                load = os.getloadavg()
                run([binaries[variant], tops[kind], coords[kind], frames[kind], str(step), directory],
                    directory, 600, 6 * 1024**3, parse_json=False)
                data = phase2.load_json((directory / 'capture.json').read_text())
                geometry = phase2.verify_history(directory / 'constraints.jsonl', 8)
                if (data['completed_steps'] != 8 or data['trial_interval'] != 4 or
                    data['trial_count'] != 2 or len(data['decisions']) != 2 or
                    len(data['samples']) != 1 or len(data['step_seconds']) != 8 or
                    not math.isfinite(data['loop_wall_seconds']) or data['loop_wall_seconds'] <= 0):
                    raise ValueError(f'incomplete timing: {directory}')
                sample = data['samples'][0]
                if any(not math.isfinite(sample[k]) for k in ('temperature_k', 'volume_nm3', 'potential_kj_mol')):
                    raise ValueError(f'nonfinite timing sample: {directory}')
                row = {'kind': kind, 'order': index, 'variant': variant, 'load_before': load,
                       'loop_seconds': data['loop_wall_seconds'],
                       'process_seconds': phase2.load_json((directory / 'process.json').read_text())['wall_seconds'],
                       'decisions': data['decisions'], 'sample': sample, 'geometry': geometry}
                group.append(row)
                report['cases'].append(row)
                phase2.write_json(output / f'{kind}-{index}-result.json', row)
                print(json.dumps(row), flush=True)
            reference = next(x for x in group if x['variant'] == 'baseline')
            for row in group:
                a, b = row['sample'], reference['sample']
                if (row['decisions'] != reference['decisions'] or
                    abs(a['temperature_k'] - b['temperature_k']) > 0.01 or
                    abs(a['volume_nm3'] - b['volume_nm3']) > 1e-7 or
                    abs(a['potential_kj_mol'] - b['potential_kj_mol']) > 0.01 + 1e-5 * abs(b['potential_kj_mol'])):
                    raise ValueError(f'{kind} {row["order"]}: numerical comparison failed')
        if any(not Path(path).is_file() or phase2.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('pinned input changed during benchmark')
        report['mean_loop_seconds'] = {kind: {variant: statistics.mean(
            x['loop_seconds'] for x in report['cases'] if x['kind'] == kind and x['variant'] == variant)
            for variant in ('baseline', 'candidate')} for kind in ('popc', 'walp')}
        report['status'] = 'bounded_paired_timing_completed_qualification_open'
    except Exception as error:
        report['failure'] = f'{type(error).__name__}: {error}'
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p)
                               for p in sorted(output.rglob('*')) if p.is_file()}
    phase2.write_json(output / 'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] != 'bounded_paired_timing_completed_qualification_open')


if __name__ == '__main__':
    raise SystemExit(main())
