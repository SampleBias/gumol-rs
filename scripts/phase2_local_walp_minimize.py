#!/usr/bin/env python3
"""Run bounded WALP23/POPC preparation on the independently checked assembly."""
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
GATE = RESEARCH / 'gates/20261109/phase-02-build'
PROTOCOL = GATE / 'local-walp-minimization-protocol-v1.json'
BASE = GATE / 'membrane-preparation-protocol-v1.json'
PME = GATE / 'membrane-pme-resource-followup-v1.json'
GRID = GATE / 'membrane-minimizer-resource-followup-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--assembly', type=Path, required=True)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--worker', action='store_true')
    args = parser.parse_args()
    args.assembly, args.reference, args.output = (p.resolve() for p in (args.assembly, args.reference, args.output))
    topology = args.assembly / 'assembly/walp23-popc.prmtop'
    coordinates = args.assembly / 'assembly/walp23-popc.inpcrd'
    if args.worker:
        resource.setrlimit(resource.RLIMIT_AS, (4 * 1024**3,) * 2)
        import phase2_membranes
        settings = phase2.load_json(BASE.read_text())
        settings['ewald_accuracy'] = phase2.load_json(PME.read_text())['preparation_ewald_accuracy']
        worker_args = argparse.Namespace(kind='walp', topology=topology, coordinates=coordinates,
                                         output=args.output, coarse_minimizer=True)
        print(json.dumps(phase2_membranes.minimize(worker_args, settings), allow_nan=False))
        return 0
    protocol = phase2.load_json(PROTOCOL.read_text())
    if phase2.sha(args.assembly / 'manifest.json') != protocol['assembly_manifest_sha256'] or phase2.sha(args.reference / 'manifest.json') != protocol['reference_manifest_sha256']:
        raise ValueError('assembly or reference manifest differs')
    assembly = phase2.load_json((args.assembly / 'manifest.json').read_text())
    reference = phase2.load_json((args.reference / 'manifest.json').read_text())
    if assembly['status'] != 'local_assembly_audit_passed' or reference['status'] != 'fixed_state_comparison_passed':
        raise ValueError('assembly audit or independent reference did not pass')
    for path in (topology, coordinates):
        digest = phase2.sha(path)
        if assembly['output_sha256'][path.name] != digest or reference['source_sha256'].get(str(path)) != digest:
            raise ValueError(f'input differs from the independently compared assembly: {path}')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    args.output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_membranes.py',
             ROOT / 'scripts/phase2_geometry.py', ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             RESEARCH / 'rigid_water_constraints.py', PROTOCOL, BASE, PME, GRID, phase2.PROFILE, topology, coordinates,
             args.assembly / 'manifest.json', args.reference / 'manifest.json']
    pins = phase2.snapshot_sources(files, args.output)
    git = lambda *parts: subprocess.check_output(['git', '-C', str(ROOT), *parts])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    (args.output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins, 'source_commit': commit,
              'tracked_diff_sha256': phase2.sha(args.output / 'tracked.patch'), 'reference_versions': versions,
              'scope': protocol['interpretation'], 'address_space_limit_bytes': 4*1024**3, 'wall_limit_seconds': 900,
              'resource_note': 'A separately bounded POPC minimization may overlap; not standalone throughput.'}
    worker_output = args.output / 'preparation'
    worker_output.mkdir()
    try:
        command = [sys.executable, str(Path(__file__).resolve()), '--worker', '--assembly', str(args.assembly),
                   '--reference', str(args.reference), '--output', str(worker_output)]
        report['command'] = command
        env = {**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '2'}
        started = time.monotonic()
        with (args.output / 'worker.stdout').open('x') as stdout, (args.output / 'worker.stderr').open('x') as stderr:
            code, rss = phase2_molecular_npt.capture_process(command, stdout, stderr, env, 900, False, False)
        report.update(exit_code=code, peak_rss_kib=rss, elapsed_seconds=time.monotonic()-started)
        if code:
            raise RuntimeError('preparation worker failed; see retained stderr')
        result = phase2.load_json((args.output / 'worker.stdout').read_text())
        if result['status'] not in ('constrained_minimization_screens_passed', 'minimization_unresolved'):
            raise ValueError('unexpected minimization status')
        if result['atoms'] != 30976 or result['constraints'] != 24867:
            raise ValueError('prepared atom or constraint count differs')
        report['measurements'] = result
        if any(phase2.sha(path) != digest for path, digest in pins.items()) or git('rev-parse', 'HEAD').decode().strip() != commit:
            raise ValueError('pinned source, input or HEAD changed during preparation')
        report['status'] = result['status']
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    report['output_sha256'] = {path.name: phase2.sha(path) for path in worker_output.iterdir() if path.is_file()}
    phase2.write_json(args.output / 'manifest.json', report)
    print(f"{report['status']}: {args.output / 'manifest.json'}")
    return 0 if report['status'] == 'constrained_minimization_screens_passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
