#!/usr/bin/env python3
"""Check a CPU PME reference mesh against direct Ewald on retained states."""
import argparse
from pathlib import Path
import subprocess

import phase2
import phase2_ensemble

ROOT = phase2.ROOT
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE / 'local-momentum-cpu96-preflight-v1.json'
GRID = GATE / 'ensemble-reference-resource-followup-v4.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--native', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    native, fixture, output = (p.resolve() for p in (args.native, args.fixture, args.output))
    protocol = phase2.load_json(PROTOCOL.read_text())
    if phase2.sha(native / 'manifest.json') != protocol['native_manifest_sha256'] or phase2.sha(fixture / 'manifest.json') != protocol['fixture_manifest_sha256']:
        raise ValueError('native or fixture manifest differs')
    previous = phase2.load_json((native / 'manifest.json').read_text())
    fixture_manifest = phase2.load_json((fixture / 'manifest.json').read_text())
    if previous['status'] != 'bounded_multiseed_checks_completed' or len(previous['cases']) != 6:
        raise ValueError('six completed native cases are required')
    for name, digest in fixture_manifest['output_sha256'].items():
        if phase2.sha(fixture / name) != digest:
            raise ValueError(f'fixture changed: {name}')
    grid = phase2.load_json(GRID.read_text())
    if grid['reference_pme_grid'] != [96, 96, 96] or grid['reference_pme_alpha_per_nm'] != 6.393:
        raise ValueError('reference PME parameters differ')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml'
    if phase2.sha(xml) != fixture_manifest['force_field_xml_sha256']:
        raise ValueError('reference XML changed')
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_ensemble.py',
             ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             PROTOCOL, GRID, phase2.PROFILE, xml, native / 'manifest.json', fixture / 'manifest.json', fixture / 'tip3p.pdb']
    for case in previous['cases']:
        directory = native / f"{case['timestep_fs']}fs-{case['replica']}"
        if case['status'] != 'completed' or phase2.sha(directory / 'capture.json') != case['capture_sha256']:
            raise ValueError('retained native capture differs')
        files.extend([directory / 'capture.json', directory / 'settings.json'])
    output.mkdir(parents=True, exist_ok=False)
    pins = phase2.snapshot_sources(files, output)
    commit = subprocess.check_output(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'], text=True).strip()
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins, 'source_commit': commit,
              'reference_versions': versions, 'cases': [], 'scope': protocol['interpretation']}
    try:
        for previous_case in previous['cases']:
            dt, replica = previous_case['timestep_fs'], previous_case['replica']
            capture = phase2.load_json((native / f'{dt}fs-{replica}/capture.json').read_text())
            if capture['completed_steps'] != 1000 or [f['step'] for f in capture['checkpoints']] != [200, 400, 600, 800, 1000]:
                raise ValueError('checkpoint schedule differs')
            case = {'timestep_fs': dt, 'replica': replica,
                    'comparison': phase2_ensemble.numerical_checks(fixture, capture['checkpoints'], True, grid)}
            report['cases'].append(case)
            print(f"{dt} fs replica {replica}: {'passed' if case['comparison']['passed'] else 'failed'}", flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('pinned source or input changed during preflight')
        report['status'] = 'retained_state_cpu96_comparison_passed' if all(c['comparison']['passed'] for c in report['cases']) else 'retained_state_cpu96_comparison_failed'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'retained_state_cpu96_comparison_passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
