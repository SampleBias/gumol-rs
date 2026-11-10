#!/usr/bin/env python3
"""Compare retained momentum checkpoints against independent OpenMM forces."""
import argparse
from pathlib import Path

import phase2
import phase2_ensemble

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/momentum-independent-checkpoint-protocol-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--attempt', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    attempt, fixture, output = (p.resolve() for p in (args.attempt, args.fixture, args.output))
    protocol = phase2.load_json(PROTOCOL.read_text())
    if phase2.sha(attempt / 'manifest.json') != protocol['native_attempt_manifest_sha256']:
        raise ValueError('native attempt manifest differs')
    if phase2.sha(fixture / 'tip3p.pdb') != protocol['reference_fixture_pdb_sha256']:
        raise ValueError('reference fixture differs')
    native = phase2.load_json((attempt / 'manifest.json').read_text())
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_ensemble.py',
             ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py', PROTOCOL, phase2.PROFILE,
             attempt / 'manifest.json', fixture / 'tip3p.pdb']
    for index, label in enumerate(('1fs', '2fs')):
        capture = attempt / label / 'capture.json'
        if phase2.sha(capture) != native['cases'][index]['sha256']['capture.json']:
            raise ValueError(f'{label} capture differs')
        files.append(capture)
    import openmm.app as app
    files.append(Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    output.mkdir(parents=True, exist_ok=False)
    pins = phase2.snapshot_sources(files, output)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins,
              'reference_versions': versions, 'cases': [], 'scope': protocol['interpretation']}
    try:
        for label in ('1fs', '2fs'):
            capture = phase2.load_json((attempt / label / 'capture.json').read_text())
            frames = capture['checkpoints']
            if capture['completed_steps'] != 1000 or [frame['step'] for frame in frames] != [200, 400, 600, 800, 1000]:
                raise ValueError(f'{label} checkpoint schedule differs')
            case = {'name': label, 'steps': [frame['step'] for frame in frames],
                    'reference': phase2_ensemble.numerical_checks(fixture, frames)}
            report['cases'].append(case)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('a pinned input changed during comparison')
        report['status'] = 'fixed_state_comparison_passed' if all(c['reference']['passed'] for c in report['cases']) else 'fixed_state_comparison_failed'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'fixed_state_comparison_passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
