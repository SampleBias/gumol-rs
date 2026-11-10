#!/usr/bin/env python3
"""Run the fixed, bounded native-water momentum observation protocol."""
import argparse
import json
import math
import os
import platform
from pathlib import Path
import subprocess
import time

import phase2

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/momentum-observation-protocol-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    binary, fixture, output = args.binary.resolve(), args.fixture.resolve(), args.output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    for name, key in [('tip3p.prmtop', 'topology_sha256'), ('tip3p.inpcrd', 'coordinates_sha256')]:
        if phase2.sha(fixture / name) != protocol['fixture'][key]:
            raise ValueError(f'fixture hash differs: {name}')
    output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', PROTOCOL, ROOT / 'examples/phase2_ensemble.rs',
             ROOT / 'Cargo.lock', binary, fixture / 'tip3p.prmtop', fixture / 'tip3p.inpcrd']
    pins = phase2.snapshot_sources(files, output)
    report = {'schema_version': 1, 'status': 'incomplete', 'protocol_sha256': phase2.sha(PROTOCOL),
              'source_sha256': pins, 'platform': platform.platform(), 'cases': [],
              'scope': protocol['interpretation']}
    try:
        for label, dt, enabled in [('1fs', 1.0, True), ('2fs', 2.0, True), ('1fs-control', 1.0, False)]:
            case = {'name': label, 'status': 'running'}
            report['cases'].append(case)
            directory = output / label
            directory.mkdir()
            settings = {'timestep_fs': dt, 'warmup_steps': 0, 'sample_steps': 1000,
                        'sample_interval': 50, 'trial_interval': 25, 'volume_change_angstrom3': 100.0,
                        'temperature_k': 303.15, 'csvr_relaxation_fs': 100.0,
                        'velocity_seed': 20261211, 'thermostat_seed': 20261212,
                        'barostat_seed': 20261213, 'pme_spacing_angstrom': 0.25,
                        'lj_energy_shift': True, 'gpu': False}
            phase2.write_json(directory / 'settings.json', settings)
            command = [str(binary), str(fixture / 'tip3p.prmtop'), str(fixture / 'tip3p.inpcrd'),
                       str(directory / 'settings.json'), str(directory)]
            if enabled:
                command.append('--momentum')
            started = time.monotonic()
            with (directory / 'stdout.txt').open('x') as stdout, (directory / 'stderr.txt').open('x') as stderr:
                result = subprocess.run(command, stdout=stdout, stderr=stderr, timeout=600,
                                        env={**os.environ, 'RAYON_NUM_THREADS': '1'}, check=False)
            case.update(exit_code=result.returncode, elapsed_seconds=time.monotonic()-started, command=command)
            if result.returncode:
                raise RuntimeError(f'{label} failed; see retained stderr')
            case['history'] = phase2.verify_history(directory / 'constraints.jsonl', 1000)
            if case['history']['constraint_count'] != 342:
                raise ValueError('fixture does not contain 342 active constraints')
            case['sha256'] = {name: phase2.sha(directory / name) for name in
                              ('samples.jsonl', 'constraints.jsonl', 'capture.json')}
            if enabled:
                rows = [phase2.load_json(line) for line in (directory / 'momentum.jsonl').read_text().splitlines()]
                if [row['step'] for row in rows] != list(range(0, 1001, 50)):
                    raise ValueError('momentum history is incomplete or reordered')
                for row in rows:
                    values = row['momentum_da_angstrom_per_fs'] + [row[k] for k in
                        ('total_mass_da', 'translation_kinetic_kj_mol', 'total_kinetic_kj_mol',
                         'internal_kinetic_kj_mol', 'internal_temperature_681_dof_k', 'reported_temperature_684_dof_k')]
                    if len(values) != 9 or not all(math.isfinite(x) for x in values):
                        raise ValueError('invalid momentum record')
                    total = row['total_kinetic_kj_mol']
                    trans = row['translation_kinetic_kj_mol']
                    internal = row['internal_kinetic_kj_mol']
                    if row['total_mass_da'] <= 0 or min(trans, internal) < 0 or not math.isclose(total, trans + internal, rel_tol=1e-12, abs_tol=1e-12):
                        raise ValueError('inconsistent kinetic decomposition')
                case['momentum'] = {'sha256': phase2.sha(directory / 'momentum.jsonl'), 'rows': len(rows),
                    'initial': rows[0], 'final': rows[-1],
                    'maximum_translation_kinetic_kj_mol': max(r['translation_kinetic_kj_mol'] for r in rows)}
            case['status'] = 'completed'
        report['instrumentation_control'] = {
            name: report['cases'][0]['sha256'][name] == report['cases'][2]['sha256'][name]
            for name in ('samples.jsonl', 'constraints.jsonl', 'capture.json')}
        if not all(report['instrumentation_control'].values()):
            raise ValueError('byte-identical instrumentation control failed; cause is undetermined')
        if any(phase2.sha(path) != pins[str(path)] for path in files):
            raise ValueError('a pinned source, input or executable changed during the run')
        report['status'] = 'observation_completed_not_ensemble_qualification'
    except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(json.dumps({'status': report['status'], 'manifest': str(output / 'manifest.json')}))
    return 0 if report['status'] == 'observation_completed_not_ensemble_qualification' else 1


if __name__ == '__main__':
    raise SystemExit(main())
