#!/usr/bin/env python3
"""Compare the recovery fixture's saved native states with CPU PME and direct Ewald."""
import argparse
from pathlib import Path
import subprocess

import phase2
import phase2_ensemble

ROOT = phase2.ROOT
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE / 'recovery-water-pme-preflight-v1.json'
GRID = GATE / 'ensemble-reference-resource-followup-v4.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--native', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    native, fixture, output = (p.resolve() for p in (args.native, args.fixture, args.output))
    protocol = phase2.load_json(PROTOCOL.read_text())
    native_manifest, fixture_manifest = native / 'manifest.json', fixture / 'manifest.json'
    if (phase2.sha(native_manifest) != protocol['water_reference_manifest_sha256'] or
            phase2.sha(fixture_manifest) != protocol['fixture_manifest_sha256']):
        raise ValueError('native or fixture manifest differs from the prospective protocol')
    previous = phase2.load_json(native_manifest.read_text())
    prepared = phase2.load_json(fixture_manifest.read_text())
    if (previous['status'] != 'bounded_fixed_state_checks_passed' or
            prepared['status'] != 'prepared-engineering-fixture' or
            [c['timestep_fs'] for c in previous['cases']] != [1.0, 2.0]):
        raise ValueError('expected successful recovery fixture and both native cases')
    for name, digest in prepared['output_sha256'].items():
        if phase2.sha(fixture / name) != digest:
            raise ValueError(f'fixture changed: {name}')
    grid = phase2.load_json(GRID.read_text())
    if grid['reference_pme_grid'] != [96, 96, 96] or grid['reference_pme_alpha_per_nm'] != 6.393:
        raise ValueError('reference PME parameters differ')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml'
    if phase2.sha(xml) != prepared['force_field_xml_sha256']:
        raise ValueError('reference XML changed')
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_ensemble.py',
             ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             PROTOCOL, GRID, phase2.PROFILE, xml, native_manifest, fixture_manifest,
             fixture / 'tip3p.prmtop', fixture / 'tip3p.inpcrd', fixture / 'tip3p.pdb']
    for case in previous['cases']:
        capture = native / f"{int(case['timestep_fs'])}fs" / 'capture.json'
        if case['status'] != 'passed' or phase2.sha(capture) != case['capture_sha256']:
            raise ValueError('native capture differs')
        files.append(capture)
    output.mkdir(parents=True, exist_ok=False)
    pins = phase2.snapshot_sources(files, output)
    commit = subprocess.check_output(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'], text=True).strip()
    diff = subprocess.check_output(['git', '-C', str(ROOT), 'diff', '--binary'])
    (output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins,
              'source_commit': commit, 'tracked_diff_sha256': phase2.sha(output / 'tracked.patch'),
              'reference_versions': versions, 'cases': [], 'scope': protocol['interpretation']}
    try:
        for case in previous['cases']:
            dt = int(case['timestep_fs'])
            capture = phase2.load_json((native / f'{dt}fs' / 'capture.json').read_text())
            if capture['completed_steps'] != 1000 or [f['step'] for f in capture['checkpoints']] != [200, 400, 600, 800, 1000]:
                raise ValueError('checkpoint schedule differs')
            comparison = phase2_ensemble.numerical_checks(fixture, capture['checkpoints'], True, grid)
            report['cases'].append({'timestep_fs': dt, 'comparison': comparison})
            print(f"{dt} fs: {'passed' if comparison['passed'] else 'failed'}", flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('pinned source or input changed during preflight')
        if subprocess.check_output(['git', '-C', str(ROOT), 'diff', '--binary']) != diff:
            raise ValueError('tracked diff changed during preflight')
        report['status'] = ('retained_recovery_state_cpu96_comparison_passed'
                            if all(c['comparison']['passed'] for c in report['cases'])
                            else 'retained_recovery_state_cpu96_comparison_failed')
    except Exception as error:
        report.update(status='failed_or_incomplete', error=str(error))
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'retained_recovery_state_cpu96_comparison_passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
