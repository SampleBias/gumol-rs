#!/usr/bin/env python3
"""Run the frozen short historical/current-build water regression control."""
import argparse
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import time

import phase2

ROOT = phase2.ROOT
RECOVERY = ROOT / 'dev_archive/generated/phase2-recovery-20261110'
HISTORICAL = RECOVERY / 'matched-water-ensemble-recovery-v3/manifest.json'
FIXTURE = RECOVERY / 'water-fixture'
BASELINE = ROOT / 'target/release/examples/phase2_ensemble'
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CURRENT_BUILD_WATER_CONTROL_20261116.md'


def compare_numbers(a, b, tolerance, label):
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            compare_numbers(x, y, tolerance, f'{label}[{i}]')
        return
    if (type(a) not in (int, float) or type(b) not in (int, float)
            or not math.isfinite(a) or not math.isfinite(b)
            or abs(a-b) > tolerance):
        raise ValueError(f'{label}: mismatch {a!r} / {b!r}, tolerance {tolerance}')


def run_case(binary, directory, settings):
    directory.mkdir()
    phase2.write_json(directory/'settings.json', settings)
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')

    def limit():
        resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))

    command = [str(binary), str(FIXTURE/'tip3p.prmtop'), str(FIXTURE/'tip3p.inpcrd'),
               str(directory/'settings.json'), str(directory), '--matched-com']
    start = time.monotonic()
    with (directory/'stdout.log').open('x') as stdout, (directory/'stderr.log').open('x') as stderr:
        result = subprocess.run(command, stdout=stdout, stderr=stderr, env=env,
                                timeout=120, preexec_fn=limit, check=False)
    if result.returncode:
        raise ValueError(f'{directory.name}: process exited {result.returncode}')
    geometry = phase2.verify_history(directory/'constraints.jsonl', 500)
    capture = phase2.load_json((directory/'capture.json').read_text())
    samples = [phase2.load_json(row) for row in (directory/'samples.jsonl').read_text().splitlines()]
    if (geometry['constraint_count'] != 342 or capture['completed_steps'] != 500
            or capture['degrees_of_freedom'] != 681 or capture['trial_count'] != 20
            or capture['momentum_projection'] != 'mass-weighted-after-each-step'
            or [c['step'] for c in capture['checkpoints']] != [100, 200, 300, 400, 500]
            or [s['step'] for s in samples] != list(range(50, 501, 50))):
        raise ValueError(f'{directory.name}: incomplete trajectory or unexpected configuration')
    for checkpoint in capture['checkpoints']:
        for key in ('positions_nm', 'forces_kj_mol_nm'):
            data = checkpoint[key]
            if not isinstance(data, list) or len(data) != 342 or any(
                    not isinstance(row, list) or len(row) != 3 for row in data):
                raise ValueError(f'{directory.name}: invalid {key} shape')
        if not isinstance(checkpoint['box_nm'], list) or len(checkpoint['box_nm']) != 3:
            raise ValueError(f'{directory.name}: invalid cell shape')
    return capture, samples, geometry, time.monotonic()-start


def compare_cases(old, new):
    a, sa, _, _ = old
    b, sb, _, _ = new
    if a['accepted_trials'] != b['accepted_trials']:
        raise ValueError('pressure accepted-trial totals differ')
    tolerances = {'positions_nm': 1e-9, 'box_nm': 1e-9,
                  'forces_kj_mol_nm': 1e-5, 'energy_kj_mol': 1e-5}
    for ac, bc in zip(a['checkpoints'], b['checkpoints']):
        for key, limit in tolerances.items():
            compare_numbers(ac[key], bc[key], limit, f"step {ac['step']} {key}")
    limits = {'step': 0, 'time_ps': 0, 'temperature_k': 1e-6,
              'kinetic_kj_mol': 1e-5, 'potential_kj_mol': 1e-5, 'volume_nm3': 1e-8}
    for ar, br in zip(sa, sb):
        for key, limit in limits.items():
            compare_numbers(ar[key], br[key], limit, f"sample {ar['step']} {key}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--current-binary', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    current, output = args.current_binary.resolve(), args.output.resolve()
    if phase2.sha(HISTORICAL) != '49a6224aca7917a6ec9ff3cc2364473bdad2205770a3490d91f2d8387c07583c':
        raise ValueError('historical manifest differs from the recorded result')
    historical = phase2.load_json(HISTORICAL.read_text())
    pinned = historical['input_sha256']
    for path in (BASELINE, FIXTURE/'tip3p.prmtop', FIXTURE/'tip3p.inpcrd'):
        if not path.is_file() or phase2.sha(path) != pinned[str(path)]:
            raise ValueError(f'historical binary or fixture differs: {path}')
    if not current.is_file() or current == BASELINE:
        raise ValueError('separate current binary required')
    source_pins = {}
    for name in pinned:
        path = Path(name)
        if not path.is_file():
            raise ValueError(f'historical input unavailable: {path}')
        source_pins[name] = phase2.sha(path)
    fixed = {str(path): phase2.sha(path) for path in (BASELINE, current, PROTOCOL, Path(__file__).resolve())}
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed_or_incomplete',
              'scope': 'Short matched-COM water regression, not ensemble or membrane acceptance.',
              'historical_manifest_sha256': phase2.sha(HISTORICAL), 'input_sha256': fixed,
              'current_commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
              'rustc': subprocess.check_output(['rustc', '--version'], cwd=ROOT, text=True).strip(),
              'build_command': 'cargo build --offline --release -p gumol --features pme --example phase2_ensemble --target-dir /tmp/gumol-phase2-current-build-20261116',
              'source_pins_sha256': source_pins, 'cases': []}
    try:
        for dt in (1, 2):
            path = RECOVERY/f'matched-water-ensemble-recovery-v3/{dt}fs-1/pressure/settings.json'
            case = next(c for c in historical['cases'] if c['timestep_fs'] == dt and c['replica'] == 1)
            if phase2.sha(path) != case['output_sha256']['pressure/settings.json']:
                raise ValueError(f'historical {dt} fs settings changed')
            settings = phase2.load_json(path.read_text())
            settings.update(warmup_steps=0, sample_steps=500, sample_interval=50)
            baseline = run_case(BASELINE, output/f'{dt}fs-baseline', settings)
            candidate = run_case(current, output/f'{dt}fs-current', settings)
            compare_cases(baseline, candidate)
            report['cases'].append({'timestep_fs': dt, 'status': 'passed',
                                    'baseline_accepted_trials': baseline[0]['accepted_trials'],
                                    'current_accepted_trials': candidate[0]['accepted_trials'],
                                    'baseline_geometry': baseline[2], 'current_geometry': candidate[2],
                                    'baseline_wall_seconds': baseline[3], 'current_wall_seconds': candidate[3]})
        if any(not Path(p).is_file() or phase2.sha(Path(p)) != h for p, h in {**source_pins, **fixed}.items()):
            raise ValueError('pinned input changed during experiment')
        report['status'] = 'short_water_regression_passed_qualification_open'
    except Exception as error:
        report['failure'] = f'{type(error).__name__}: {error}'
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p)
                               for p in sorted(output.rglob('*')) if p.is_file()}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report[k] for k in ('status', 'cases')}, allow_nan=False))
    if 'failure' in report:
        print(report['failure'])
    return int(report['status'] != 'short_water_regression_passed_qualification_open')


if __name__ == '__main__':
    raise SystemExit(main())
