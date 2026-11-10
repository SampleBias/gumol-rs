#!/usr/bin/env python3
"""Preflight CPU reference trajectory checkpoint capture against direct Ewald."""
import argparse
from pathlib import Path
import subprocess
import time

import phase2
import phase2_ensemble
import phase2_momentum_convention

ROOT = phase2.ROOT
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE / 'local-ensemble-reference-checkpoint-pilot-v1.json'
GRID = GATE / 'ensemble-reference-resource-followup-v4.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--native', type=Path, required=True)
    parser.add_argument('--preflight', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    native, preflight, fixture, output = (p.resolve() for p in (args.native, args.preflight, args.fixture, args.output))
    protocol = phase2.load_json(PROTOCOL.read_text())
    for path, key in ((native / 'manifest.json', 'native_manifest_sha256'),
                      (preflight / 'manifest.json', 'cpu96_preflight_sha256'),
                      (fixture / 'manifest.json', 'fixture_manifest_sha256')):
        if phase2.sha(path) != protocol[key]:
            raise ValueError(f'prerequisite differs: {path}')
    previous = phase2.load_json((native / 'manifest.json').read_text())
    if previous['status'] != 'bounded_multiseed_checks_completed' or phase2.load_json((preflight / 'manifest.json').read_text())['status'] != 'retained_state_cpu96_comparison_passed':
        raise ValueError('native or CPU reference preflight incomplete')
    case = previous['cases'][0]
    native_file = native / '1fs-1/momentum.jsonl'
    if (case['timestep_fs'], case['replica'], case['seeds']) != (1, 1, [20261211, 20261212, 20261213]) or phase2.sha(native_file) != case['native_momentum_sha256']:
        raise ValueError('native case identity differs')
    fixture_manifest = phase2.load_json((fixture / 'manifest.json').read_text())
    for name, digest in fixture_manifest['output_sha256'].items():
        if phase2.sha(fixture / name) != digest:
            raise ValueError(f'fixture changed: {name}')
    grid = phase2.load_json(GRID.read_text())
    if grid['reference_pme_grid'] != [96, 96, 96] or grid['reference_pme_alpha_per_nm'] != 6.393:
        raise ValueError('reference grid differs')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml'
    if phase2.sha(xml) != fixture_manifest['force_field_xml_sha256']:
        raise ValueError('reference XML changed')
    output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_ensemble.py',
             ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             ROOT / 'scripts/phase2_momentum_convention.py', PROTOCOL, GRID, phase2.PROFILE, xml,
             native / 'manifest.json', native_file, preflight / 'manifest.json', fixture / 'manifest.json',
             fixture / 'tip3p.inpcrd', fixture / 'tip3p.pdb']
    pins = phase2.snapshot_sources(files, output)
    commit = subprocess.check_output(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'], text=True).strip()
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins, 'source_commit': commit,
              'reference_versions': versions, 'scope': protocol['interpretation']}
    try:
        projection, checkpoints = {'steps': 0, 'maximum_pre_projection_kinetic_kj_mol': 0.0}, []
        steps = (200, 400, 600, 800, 1000)
        started = time.monotonic()
        rows = phase2_momentum_convention.reference_run(fixture, 1, True, projection,
            (20261211, 20261212, 20261213), 'CPU', grid, 1000, 50, steps, checkpoints)
        report['elapsed_seconds'] = time.monotonic()-started
        if projection['steps'] != 1000 or [r['step'] for r in rows] != list(range(0, 1001, 50)) or [c['step'] for c in checkpoints] != list(steps):
            raise ValueError('reference projection, sample or checkpoint schedule differs')
        phase2.write_json(output / 'reference-samples.json', rows)
        phase2.write_json(output / 'reference-checkpoints.json', checkpoints)
        report.update(projection=projection, reference_samples_sha256=phase2.sha(output / 'reference-samples.json'),
                      reference_checkpoints_sha256=phase2.sha(output / 'reference-checkpoints.json'),
                      maximum_sampled_constraint_error=max(r['sampled_constraint_max_relative_error'] for r in rows),
                      maximum_sampled_com_energy=max(r['translation_kinetic_kj_mol'] for r in rows),
                      direct_ewald_comparison=phase2_ensemble.numerical_checks(fixture, checkpoints))
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('pinned source or input changed during pilot')
        report['status'] = 'reference_checkpoint_pilot_passed' if report['direct_ewald_comparison']['passed'] else 'reference_checkpoint_pilot_failed'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'reference_checkpoint_pilot_passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
