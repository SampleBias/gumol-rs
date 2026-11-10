#!/usr/bin/env python3
"""Run a bounded multi-seed momentum-convention pipeline check."""
import argparse
import math
import os
from pathlib import Path
import subprocess
import time

import phase2
import phase2_ensemble
import phase2_momentum_convention

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/local-momentum-multiseed-protocol-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    binary, fixture, output = (p.resolve() for p in (args.binary, args.fixture, args.output))
    protocol = phase2.load_json(PROTOCOL.read_text())
    if phase2.sha(fixture / 'manifest.json') != protocol['fixture_manifest_sha256']:
        raise ValueError('fresh fixture manifest differs')
    fixture_manifest = phase2.load_json((fixture / 'manifest.json').read_text())
    if fixture_manifest['status'] != 'prepared-engineering-fixture':
        raise ValueError('fixture preparation did not pass')
    for name, digest in fixture_manifest['output_sha256'].items():
        if phase2.sha(fixture / name) != digest:
            raise ValueError(f'fixture changed: {name}')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml'
    if phase2.sha(xml) != fixture_manifest['force_field_xml_sha256']:
        raise ValueError('reference XML changed')
    output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_ensemble.py',
             ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             ROOT / 'scripts/phase2_momentum_convention.py', ROOT / 'examples/phase2_ensemble.rs',
             PROTOCOL, phase2.PROFILE, binary, xml, fixture / 'manifest.json',
             fixture / 'tip3p.prmtop', fixture / 'tip3p.inpcrd', fixture / 'tip3p.pdb']
    pins = phase2.snapshot_sources(files, output)
    git = lambda *args: subprocess.check_output(['git', '-C', str(ROOT), *args])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    (output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins,
              'source_commit': commit, 'tracked_diff_sha256': phase2.sha(output / 'tracked.patch'),
              'reference_versions': versions, 'cases': [], 'scope': protocol['interpretation']}
    env = {**os.environ, 'RAYON_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
    for dt in protocol['cases']['timestep_fs']:
        for index, seeds in enumerate(protocol['cases']['seed_triplets'], 1):
            directory = output / f'{dt}fs-{index}'
            directory.mkdir()
            case = {'timestep_fs': dt, 'replica': index, 'seeds': seeds, 'status': 'running'}
            report['cases'].append(case)
            try:
                settings = {'timestep_fs': float(dt), 'warmup_steps': 0, 'sample_steps': 1000,
                            'sample_interval': 50, 'trial_interval': 25, 'volume_change_angstrom3': 100.0,
                            'temperature_k': 303.15, 'csvr_relaxation_fs': 100.0,
                            'velocity_seed': seeds[0], 'thermostat_seed': seeds[1], 'barostat_seed': seeds[2],
                            'pme_spacing_angstrom': 0.25, 'lj_energy_shift': True, 'gpu': False}
                phase2.write_json(directory / 'settings.json', settings)
                command = [str(binary), str(fixture / 'tip3p.prmtop'), str(fixture / 'tip3p.inpcrd'),
                           str(directory / 'settings.json'), str(directory), '--internal-dof-momentum']
                case['command'] = command
                started = time.monotonic()
                with (directory / 'stdout.txt').open('x') as stdout, (directory / 'stderr.txt').open('x') as stderr:
                    result = subprocess.run(command, stdout=stdout, stderr=stderr, env=env, timeout=600, check=False)
                case.update(native_exit_code=result.returncode, native_elapsed_seconds=time.monotonic()-started)
                if result.returncode:
                    raise RuntimeError('native run failed; see retained stderr')
                case['history'] = phase2.verify_history(directory / 'constraints.jsonl', 1000)
                if case['history']['constraint_count'] != 342:
                    raise ValueError('native constraint count differs')
                capture = phase2.load_json((directory / 'capture.json').read_text())
                native = [phase2.load_json(line) for line in (directory / 'momentum.jsonl').read_text().splitlines()]
                if capture['degrees_of_freedom'] != 681 or capture['completed_steps'] != 1000 or [r['step'] for r in native] != list(range(0, 1001, 50)):
                    raise ValueError('native degrees or momentum schedule differs')
                if any(not math.isfinite(r['translation_kinetic_kj_mol']) or r['translation_kinetic_kj_mol'] < 0 for r in native):
                    raise ValueError('invalid native momentum energy')
                if [f['step'] for f in capture['checkpoints']] != [200, 400, 600, 800, 1000]:
                    raise ValueError('native checkpoint schedule differs')
                case['fixed_state_reference'] = phase2_ensemble.numerical_checks(fixture, capture['checkpoints'])
                if not case['fixed_state_reference']['passed']:
                    raise ValueError('native independent fixed-state checks failed')
                projection = {'steps': 0, 'maximum_pre_projection_kinetic_kj_mol': 0.0}
                started = time.monotonic()
                reference = phase2_momentum_convention.reference_run(fixture, dt, True, projection, seeds)
                case['reference_elapsed_seconds'] = time.monotonic()-started
                if projection['steps'] != 1000 or [r['step'] for r in reference] != list(range(0, 1001, 50)):
                    raise ValueError('reference projection or sample schedule differs')
                phase2.write_json(directory / 'reference-momentum.json', reference)
                case.update(status='completed', projection=projection,
                            native_momentum_sha256=phase2.sha(directory / 'momentum.jsonl'),
                            reference_momentum_sha256=phase2.sha(directory / 'reference-momentum.json'),
                            capture_sha256=phase2.sha(directory / 'capture.json'),
                            native_max_translation_kj_mol=max(r['translation_kinetic_kj_mol'] for r in native),
                            reference_max_translation_kj_mol=max(r['translation_kinetic_kj_mol'] for r in reference),
                            reference_max_sampled_constraint_error=max(r['sampled_constraint_max_relative_error'] for r in reference),
                            native_initial=native[0], native_final=native[-1],
                            reference_initial=reference[0], reference_final=reference[-1])
            except Exception as error:
                case.update(status='failed_or_incomplete', error=str(error))
            phase2.write_json(directory / 'result.json', case)
            print(f"{dt} fs replica {index}: {case['status']}", flush=True)
    unchanged = (all(phase2.sha(path) == digest for path, digest in pins.items())
                 and git('diff', '--binary') == diff and git('rev-parse', 'HEAD').decode().strip() == commit)
    report['inputs_unchanged'] = unchanged
    report['status'] = 'bounded_multiseed_checks_completed' if unchanged and all(c['status'] == 'completed' for c in report['cases']) else 'failed_or_incomplete'
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'bounded_multiseed_checks_completed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
