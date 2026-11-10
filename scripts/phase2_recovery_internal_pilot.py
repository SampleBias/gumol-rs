#!/usr/bin/env python3
"""Run one bounded matched-momentum recovery pilot using the existing worker."""
import argparse
from pathlib import Path
import subprocess
import time

import phase2
import phase2_internal_ensemble

ROOT = phase2.ROOT
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE / 'recovery-internal-pilot-v1.json'
GRID = GATE / 'ensemble-reference-resource-followup-v4.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--preflight', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    for name in ('binary', 'fixture', 'preflight', 'output'):
        setattr(args, name, getattr(args, name).resolve())
    protocol = phase2.load_json(PROTOCOL.read_text())
    fixture_manifest, preflight_manifest = args.fixture / 'manifest.json', args.preflight / 'manifest.json'
    if (phase2.sha(fixture_manifest) != protocol['fixture_manifest_sha256'] or
            phase2.sha(preflight_manifest) != protocol['pme_preflight_manifest_sha256']):
        raise ValueError('fixture or PME preflight does not match the prospective protocol')
    fixture = phase2.load_json(fixture_manifest.read_text())
    preflight = phase2.load_json(preflight_manifest.read_text())
    if fixture['status'] != 'prepared-engineering-fixture' or preflight['status'] != 'retained_recovery_state_cpu96_comparison_passed':
        raise ValueError('fixture or PME preflight did not pass')
    for name, digest in fixture['output_sha256'].items():
        if phase2.sha(args.fixture / name) != digest:
            raise ValueError(f'fixture changed: {name}')
    grid = phase2.load_json(GRID.read_text())
    if grid['reference_pme_grid'] != [96, 96, 96] or grid['reference_pme_alpha_per_nm'] != 6.393:
        raise ValueError('reference grid differs')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml'
    if phase2.sha(xml) != fixture['force_field_xml_sha256']:
        raise ValueError('reference XML changed')
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / '1fs-1').mkdir()
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2_internal_ensemble.py',
             ROOT / 'scripts/phase2_momentum_convention.py', ROOT / 'scripts/phase2_ensemble.py',
             ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             ROOT / 'examples/phase2_ensemble.rs', PROTOCOL, GRID, phase2.PROFILE, xml, args.binary,
             fixture_manifest, preflight_manifest, args.fixture / 'tip3p.prmtop',
             args.fixture / 'tip3p.inpcrd', args.fixture / 'tip3p.pdb']
    pins = phase2.snapshot_sources(files, args.output)
    git = lambda *parts: subprocess.check_output(['git', '-C', str(ROOT), *parts])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    (args.output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins,
              'source_commit': commit, 'tracked_diff_sha256': phase2.sha(args.output / 'tracked.patch'),
              'reference_versions': versions, 'scope': protocol['interpretation']}
    phase2.write_json(args.output / 'launch.json', report)
    try:
        args.dt, args.replica = 1, 1
        start = time.monotonic()
        code = phase2_internal_ensemble.worker(args, protocol, grid)
        result_path = args.output / '1fs-1/result.json'
        result = phase2.load_json(result_path.read_text())
        report.update(elapsed_seconds=time.monotonic() - start, worker_exit_code=code,
                      worker_result_sha256=phase2.sha(result_path), case=result)
        if any(phase2.sha(path) != digest for path, digest in pins.items()) or git('rev-parse', 'HEAD').decode().strip() != commit or git('diff', '--binary') != diff:
            raise ValueError('pinned source, input, HEAD or tracked diff changed during pilot')
        report['status'] = 'bounded_recovery_pipeline_pilot_passed' if code == 0 and result['status'] == 'completed' else 'bounded_recovery_pipeline_pilot_unresolved'
    except Exception as error:
        report.update(status='failed_or_incomplete', error=str(error))
    phase2.write_json(args.output / 'manifest.json', report)
    print(f"{report['status']}: {args.output / 'manifest.json'}")
    return 0 if report['status'] == 'bounded_recovery_pipeline_pilot_passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
