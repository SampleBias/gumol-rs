#!/usr/bin/env python3
"""Compare retained native momentum with a post-step COM-projected reference."""
import argparse
from pathlib import Path
import subprocess

import phase2
import phase2_momentum_convention

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/local-momentum-projection-followup-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--native', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    native, fixture, output = (p.resolve() for p in (args.native, args.fixture, args.output))
    protocol = phase2.load_json(PROTOCOL.read_text())
    if phase2.sha(native / 'manifest.json') != protocol['native_manifest_sha256']:
        raise ValueError('retained native manifest differs')
    previous = phase2.load_json((native / 'manifest.json').read_text())
    if previous['status'] != 'bounded_observation_completed':
        raise ValueError('prior native observation is incomplete')
    fixture_manifest = phase2.load_json((fixture / 'manifest.json').read_text())
    if previous['source_sha256'].get(str(fixture / 'manifest.json')) != phase2.sha(fixture / 'manifest.json'):
        raise ValueError('fixture manifest differs from the native observation')
    for name, digest in fixture_manifest['output_sha256'].items():
        if phase2.sha(fixture / name) != digest:
            raise ValueError(f'fixture changed: {name}')
    for index, dt in enumerate((1, 2)):
        if phase2.sha(native / f'{dt}fs/momentum.jsonl') != previous['cases'][index]['native_momentum_sha256']:
            raise ValueError('native momentum history changed')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml'
    if phase2.sha(xml) != fixture_manifest['force_field_xml_sha256']:
        raise ValueError('reference XML changed')
    output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_ensemble.py',
             ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             ROOT / 'scripts/phase2_momentum_convention.py', PROTOCOL, phase2.PROFILE, xml,
             fixture / 'manifest.json', fixture / 'tip3p.inpcrd', fixture / 'tip3p.pdb', native / 'manifest.json',
             native / '1fs/momentum.jsonl', native / '2fs/momentum.jsonl']
    pins = phase2.snapshot_sources(files, output)
    commit = subprocess.check_output(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'], text=True).strip()
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins,
              'source_commit': commit, 'reference_versions': versions, 'cases': [],
              'scope': protocol['interpretation']}
    try:
        for index, dt in enumerate((1, 2)):
            stats = {'steps': 0, 'maximum_pre_projection_kinetic_kj_mol': 0.0}
            rows = phase2_momentum_convention.reference_run(fixture, dt, True, stats)
            if stats['steps'] != 1000 or [r['step'] for r in rows] != list(range(0, 1001, 50)):
                raise ValueError('reference projection or sample schedule is incomplete')
            destination = output / f'{dt}fs-reference.json'
            phase2.write_json(destination, rows)
            case = {'timestep_fs': dt, 'status': 'completed', 'projection': stats,
                    'reference_momentum_sha256': phase2.sha(destination),
                    'native_max_translation_kj_mol': previous['cases'][index]['native_max_translation_kj_mol'],
                    'reference_max_post_projection_translation_kj_mol': max(r['translation_kinetic_kj_mol'] for r in rows),
                    'reference_max_sampled_constraint_error': max(r['sampled_constraint_max_relative_error'] for r in rows),
                    'reference_initial': rows[0], 'reference_final': rows[-1],
                    'native_initial': previous['cases'][index]['native_initial'],
                    'native_final': previous['cases'][index]['native_final']}
            report['cases'].append(case)
            print(f'{dt} fs: completed', flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('pinned source or input changed during run')
        report['status'] = 'bounded_projected_reference_completed'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'bounded_projected_reference_completed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
