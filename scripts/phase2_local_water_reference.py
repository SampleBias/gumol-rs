#!/usr/bin/env python3
"""Run the fresh local water fixture against independent OpenMM checkpoints."""
import argparse
import os
from pathlib import Path
import subprocess
import time

import phase2
import phase2_ensemble

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/local-water-reference-protocol-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--protocol', type=Path, default=PROTOCOL,
                        help='Prospective protocol containing the fixture manifest hash')
    args = parser.parse_args()
    binary, fixture, output = (p.resolve() for p in (args.binary, args.fixture, args.output))
    protocol_path = args.protocol.resolve()
    protocol = phase2.load_json(protocol_path.read_text())
    baseline = phase2.load_json(PROTOCOL.read_text())
    for key in ('schema_version', 'native', 'checks', 'limits'):
        if protocol.get(key) != baseline.get(key):
            raise ValueError(f'protocol {key} differs from the implemented baseline')
    if phase2.sha(fixture / 'manifest.json') != protocol['fixture_manifest_sha256']:
        raise ValueError('fresh fixture manifest differs')
    fixture_manifest = phase2.load_json((fixture / 'manifest.json').read_text())
    if fixture_manifest['status'] != 'prepared-engineering-fixture':
        raise ValueError('fixture preparation did not pass')
    for name, digest in fixture_manifest['output_sha256'].items():
        if phase2.sha(fixture / name) != digest:
            raise ValueError(f'fixture bytes changed: {name}')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml'
    if phase2.sha(xml) != fixture_manifest['force_field_xml_sha256']:
        raise ValueError('reference force-field XML changed')
    output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_ensemble.py',
             ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             ROOT / 'examples/phase2_ensemble.rs', protocol_path, PROTOCOL, phase2.PROFILE, binary, xml,
             fixture / 'manifest.json', fixture / 'tip3p.prmtop', fixture / 'tip3p.inpcrd', fixture / 'tip3p.pdb']
    pins = phase2.snapshot_sources(files, output)
    git = lambda *args: subprocess.check_output(['git', '-C', str(ROOT), *args])
    commit = git('rev-parse', 'HEAD').decode().strip()
    diff = git('diff', '--binary')
    (output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins,
              'source_commit': commit, 'tracked_diff_sha256': phase2.sha(output / 'tracked.patch'),
              'reference_versions': versions, 'cases': [], 'scope': protocol['interpretation']}
    env = {**os.environ, 'RAYON_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
    try:
        for dt in (1.0, 2.0):
            directory = output / f'{int(dt)}fs'
            directory.mkdir()
            static = directory / 'static'
            static.mkdir()
            settings = {'timestep_fs': dt, 'warmup_steps': 0, 'sample_steps': 1000,
                        'sample_interval': 50, 'trial_interval': 25, 'volume_change_angstrom3': 100.0,
                        'temperature_k': 303.15, 'csvr_relaxation_fs': 100.0,
                        'velocity_seed': 20261211, 'thermostat_seed': 20261212,
                        'barostat_seed': 20261213, 'pme_spacing_angstrom': 0.25,
                        'lj_energy_shift': True, 'gpu': False}
            phase2.write_json(directory / 'settings.json', settings)
            base = [str(binary), str(fixture / 'tip3p.prmtop'), str(fixture / 'tip3p.inpcrd'),
                    str(directory / 'settings.json')]
            case = {'timestep_fs': dt, 'status': 'running', 'commands': []}
            report['cases'].append(case)
            for label, command in [('static', base + [str(static), '--static']), ('dynamics', base + [str(directory)])]:
                started = time.monotonic()
                with (directory / f'{label}.stdout').open('x') as stdout, (directory / f'{label}.stderr').open('x') as stderr:
                    result = subprocess.run(command, stdout=stdout, stderr=stderr, env=env, timeout=600, check=False)
                case['commands'].append({'label': label, 'argv': command, 'exit_code': result.returncode,
                                         'elapsed_seconds': time.monotonic()-started})
                if result.returncode:
                    raise RuntimeError(f'{dt} fs {label} failed; see retained stderr')
            case['history'] = phase2.verify_history(directory / 'constraints.jsonl', 1000)
            if case['history']['constraint_count'] != 342:
                raise ValueError('constraint count differs')
            capture = phase2.load_json((directory / 'capture.json').read_text())
            initial = phase2.load_json((static / 'capture.json').read_text())
            frames = capture['checkpoints']
            if capture['completed_steps'] != 1000 or [f['step'] for f in frames] != [200, 400, 600, 800, 1000]:
                raise ValueError('native capture is incomplete')
            case['reference'] = phase2_ensemble.numerical_checks(fixture, [initial, *frames])
            case['capture_sha256'] = phase2.sha(directory / 'capture.json')
            case['static_capture_sha256'] = phase2.sha(static / 'capture.json')
            case['status'] = 'passed' if case['reference']['passed'] else 'reference_failed'
            print(f"{int(dt)} fs: {case['status']}", flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()) or git('diff', '--binary') != diff or git('rev-parse', 'HEAD').decode().strip() != commit:
            raise ValueError('tracked source, pinned input or HEAD changed during run')
        report['status'] = 'bounded_fixed_state_checks_passed' if all(c['status'] == 'passed' for c in report['cases']) else 'reference_comparison_failed'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'bounded_fixed_state_checks_passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
