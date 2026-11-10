#!/usr/bin/env python3
"""Refine audited unrestrained local membrane preparation checkpoints."""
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
BASE = GATE / 'membrane-preparation-protocol-v1.json'
PME = GATE / 'membrane-pme-resource-followup-v1.json'
GRID = GATE / 'membrane-minimizer-resource-followup-v1.json'
REFINEMENT = GATE / 'membrane-force-refinement-v1.json'
CONTINUOUS = GATE / 'membrane-continuous-optimizer-followup-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind', choices=['popc', 'walp'], required=True)
    parser.add_argument('--prior', type=Path, required=True)
    parser.add_argument('--topology', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--worker', action='store_true')
    args = parser.parse_args()
    args.prior, args.topology, args.output = (p.resolve() for p in (args.prior, args.topology, args.output))
    local_protocol = GATE / f'local-{args.kind}-refinement-protocol-v1.json'
    selected = CONTINUOUS if args.kind == 'popc' else REFINEMENT
    checkpoint = args.prior / 'preparation/stage-4.inpcrd'
    if args.worker:
        resource.setrlimit(resource.RLIMIT_AS, (4 * 1024**3,) * 2)
        import phase2_membranes
        settings, refinement = phase2.load_json(BASE.read_text()), phase2.load_json(selected.read_text())
        settings['ewald_accuracy'] = phase2.load_json(PME.read_text())['preparation_ewald_accuracy']
        settings['minimization_iteration_schedule'] = refinement['iteration_schedule']
        settings['minimization_tolerance_kj_mol_nm'] = refinement['optimizer_tolerance_kj_mol_nm']
        settings['popc_restraint_k_kj_mol_nm2'] = refinement['restraint_schedule_kj_mol_nm2']
        settings['walp_restraint_k_kj_mol_nm2'] = refinement['restraint_schedule_kj_mol_nm2']
        if args.kind == 'popc':
            settings['optimizer_constraint_tolerance'] = refinement['optimizer_constraint_tolerance']
            settings['coordinate_projection_tolerance'] = refinement['coordinate_projection_tolerance']
            settings['continuous_optimizer'] = True
        worker_args = argparse.Namespace(kind=args.kind, topology=args.topology, coordinates=checkpoint,
                                         output=args.output, coarse_minimizer=True)
        print(json.dumps(phase2_membranes.minimize(worker_args, settings), allow_nan=False))
        return 0
    protocol = phase2.load_json(local_protocol.read_text())
    if phase2.sha(args.prior / 'manifest.json') != protocol['prior_manifest_sha256']:
        raise ValueError('prior manifest differs')
    prior = phase2.load_json((args.prior / 'manifest.json').read_text())
    if prior['status'] != 'minimization_unresolved' or prior['source_sha256'].get(str(args.topology)) != phase2.sha(args.topology):
        raise ValueError('prior attempt is not the closed unresolved preparation for this topology')
    record_path = args.prior / 'preparation/stage-4.json'
    for path in (checkpoint, record_path):
        if prior['output_sha256'].get(path.name) != phase2.sha(path):
            raise ValueError(f'prior checkpoint artifact changed: {path}')
    record = phase2.load_json(record_path.read_text())
    if phase2.sha(checkpoint) != protocol['resume_coordinate_sha256'] or record['coordinate_sha256'] != phase2.sha(checkpoint):
        raise ValueError('prior checkpoint coordinate hash differs')
    if record['restraint_k'] != 0:
        raise ValueError('checkpoint has nonzero restraints')
    phase2.number(record['constraint_error'], 'constraint error', upper=1e-4)
    phase2.number(record['serialized_constraint_error'], 'serialized constraint error', upper=1e-4)
    phase2.number(record['contact']['distance_nm'], 'contact', lower=.2)
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    args.output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_membranes.py',
             ROOT / 'scripts/phase2_refine_membranes.py', ROOT / 'scripts/phase2_geometry.py',
             ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             RESEARCH / 'rigid_water_constraints.py', local_protocol, BASE, PME, GRID, selected,
             phase2.PROFILE, args.topology, args.prior / 'manifest.json', record_path, checkpoint]
    pins = phase2.snapshot_sources(files, args.output)
    git = lambda *parts: subprocess.check_output(['git', '-C', str(ROOT), *parts])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    (args.output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'incomplete', 'kind': args.kind, 'source_sha256': pins,
              'source_commit': commit, 'tracked_diff_sha256': phase2.sha(args.output / 'tracked.patch'),
              'reference_versions': versions, 'scope': protocol['interpretation'],
              'address_space_limit_bytes': 4*1024**3, 'wall_limit_seconds': 900,
              'resource_note': 'The separately bounded membrane refinement may overlap; not standalone throughput.'}
    worker_output = args.output / 'refinement'
    worker_output.mkdir()
    try:
        command = [sys.executable, str(Path(__file__).resolve()), '--worker', '--kind', args.kind,
                   '--prior', str(args.prior), '--topology', str(args.topology), '--output', str(worker_output)]
        report['command'] = command
        env = {**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '2'}
        started = time.monotonic()
        with (args.output / 'worker.stdout').open('x') as stdout, (args.output / 'worker.stderr').open('x') as stderr:
            code, rss = phase2_molecular_npt.capture_process(command, stdout, stderr, env, 900, False, False)
        report.update(exit_code=code, peak_rss_kib=rss, elapsed_seconds=time.monotonic()-started)
        if code:
            raise RuntimeError('refinement worker failed; see retained stderr')
        result = phase2.load_json((args.output / 'worker.stdout').read_text())
        if result['status'] not in ('constrained_minimization_screens_passed', 'minimization_unresolved'):
            raise ValueError('unexpected refinement status')
        expected = (32512, 25856) if args.kind == 'popc' else (30976, 24867)
        if (result['atoms'], result['constraints']) != expected:
            raise ValueError('refinement atom or constraint count differs')
        report['measurements'] = result
        if any(phase2.sha(path) != digest for path, digest in pins.items()) or git('rev-parse', 'HEAD').decode().strip() != commit:
            raise ValueError('pinned source, input or HEAD changed during refinement')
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
