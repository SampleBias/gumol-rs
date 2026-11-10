#!/usr/bin/env python3
"""Assemble and audit WALP23/POPC from locally reconstructed inputs."""
import argparse
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import phase2
import phase2_molecular_npt

ROOT = phase2.ROOT
RESEARCH = ROOT / 'research-results/20261030-sod3-cxcr4'
PROTOCOL = RESEARCH / 'gates/20261109/phase-02-build/local-walp-assembly-protocol-v1.json'
SCAFFOLD = RESEARCH / 'gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--conversion', type=Path, required=True)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--worker', action='store_true')
    args = parser.parse_args()
    args.conversion, args.reference, args.output = (p.resolve() for p in
                                                    (args.conversion, args.reference, args.output))
    amber = args.conversion / 'converted/popc-pairs-normalized.prmtop'
    restart = args.conversion / 'converted/popc-pairs.inpcrd'
    if args.worker:
        resource.setrlimit(resource.RLIMIT_AS, (4 * 1024**3,) * 2)
        import phase2_membranes
        worker_args = argparse.Namespace(topology=amber, coordinates=restart, output=args.output)
        print(json.dumps(phase2_membranes.assembly(worker_args), allow_nan=False))
        return 0
    protocol = phase2.load_json(PROTOCOL.read_text())
    if phase2.sha(args.conversion / 'manifest.json') != protocol['conversion_manifest_sha256'] or phase2.sha(args.reference / 'manifest.json') != protocol['popc_reference_manifest_sha256']:
        raise ValueError('conversion or reference manifest differs')
    conversion = phase2.load_json((args.conversion / 'manifest.json').read_text())
    reference = phase2.load_json((args.reference / 'manifest.json').read_text())
    if conversion['status'] != 'local_conversion_completed_unqualified' or reference['status'] != 'fixed_state_comparison_passed':
        raise ValueError('conversion or independent source comparison failed')
    for path in (amber, restart):
        digest = phase2.sha(path)
        if digest != conversion['comparison_to_historical'][path.name]['sha256'] or reference['source_sha256'].get(str(path)) != digest:
            raise ValueError(f'POPC input is not the compared conversion: {path}')
    if phase2.sha(SCAFFOLD) != protocol['scaffold_sha256']:
        raise ValueError('WALP scaffold differs')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/protein.ff14SB.xml'
    args.output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_membranes.py',
             ROOT / 'scripts/phase2_geometry.py', ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             RESEARCH / 'assemble_walp23_popc.py', RESEARCH / 'validate_popc_source_gromacs.py',
             RESEARCH / 'rigid_water_constraints.py', PROTOCOL, phase2.PROFILE, SCAFFOLD, xml, amber, restart,
             args.conversion / 'manifest.json', args.reference / 'manifest.json']
    pins = phase2.snapshot_sources(files, args.output)
    git = lambda *parts: subprocess.check_output(['git', '-C', str(ROOT), *parts])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    (args.output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins, 'source_commit': commit,
              'tracked_diff_sha256': phase2.sha(args.output / 'tracked.patch'), 'reference_versions': versions,
              'scope': protocol['interpretation']}
    try:
        worker_output = args.output / 'assembly'
        worker_output.mkdir()
        command = [sys.executable, str(Path(__file__).resolve()), '--worker', '--conversion', str(args.conversion),
                   '--reference', str(args.reference), '--output', str(worker_output)]
        report['command'] = command
        env = {**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1'}
        started = time.monotonic()
        with (args.output / 'worker.stdout').open('x') as stdout, (args.output / 'worker.stderr').open('x') as stderr:
            code, rss = phase2_molecular_npt.capture_process(command, stdout, stderr, env, 240, False, False)
        report.update(exit_code=code, peak_rss_kib=rss, elapsed_seconds=time.monotonic()-started,
                      address_space_limit_bytes=4*1024**3)
        if code:
            raise RuntimeError('assembly worker failed; see retained stderr')
        result = phase2.load_json((args.output / 'worker.stdout').read_text())
        if (result['atoms'], result['peptide_atoms'], result['lipids'], result['waters']) != (30976, 373, 114, 5109):
            raise ValueError('assembly atom or molecule counts differ')
        if result['removed_lipids_by_leaflet'] != [7, 7] or result['minimum_peptide_environment_heavy_distance_angstrom'] < 2.5:
            raise ValueError('assembly placement or lipid removal differs')
        report['measurements'] = result
        report['output_sha256'] = {path.name: phase2.sha(path) for path in worker_output.iterdir() if path.is_file()}
        if set(report['output_sha256']) != {'peptide.prmtop', 'walp23-popc.prmtop', 'walp23-popc.inpcrd', 'mapping.json'}:
            raise ValueError('assembly output set differs')
        if any(phase2.sha(path) != digest for path, digest in pins.items()) or git('diff', '--binary') != diff or git('rev-parse', 'HEAD').decode().strip() != commit:
            raise ValueError('tracked source, pinned input or HEAD changed during assembly')
        report['status'] = 'local_assembly_audit_passed'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(args.output / 'manifest.json', report)
    print(f"{report['status']}: {args.output / 'manifest.json'}")
    return 0 if report['status'] == 'local_assembly_audit_passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
