#!/usr/bin/env python3
"""Prospective static related-state comparison of two isolated Ewald rules."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
from prepare_revised_ewald_probe import revised, REL, ROOT
from validate_ewald_axis_permutations import within

GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
WORKER = ROOT/'research-results/20261030-sod3-cxcr4/audit_reciprocal_popc_reference_precision.py'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('old-binary', 'new-binary', 'new-source', 'states', 'generation',
                 'prior-experiment', 'work-dir', 'output'):
        parser.add_argument('--'+name, required=True, type=Path)
    args = parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new paths')
    generation = json.loads(args.generation.read_text())
    prior = json.loads(args.prior_experiment.read_text())
    if generation['status'] != 'passed' or len(generation['cases']) != 3:
        raise ValueError('state generation failed')
    if prior['input_sha256'].get(str(args.old_binary)) != sha(args.old_binary):
        raise ValueError('old binary differs from previous experiment')
    if (args.new_source/REL).read_text() != revised((ROOT/REL).read_text()):
        raise ValueError('new source differs from declared candidate')
    paths = [args.old_binary, args.new_binary, args.new_source/REL, ROOT/REL, args.generation,
             args.prior_experiment, Path(__file__).resolve(), WORKER,
             ROOT/'research-results/20261030-sod3-cxcr4/prepare_revised_ewald_probe.py',
             ROOT/'research-results/20261030-sod3-cxcr4/validate_ewald_axis_permutations.py',
             GATE/'EWALD_REVISED_RULE_HELDOUT_PROTOCOL.md', GATE/'ewald-revised-rule-experimental.patch']
    for item in generation['cases']:
        directory = args.states/str(item['seed'])
        for file, field in (('popc-smoke.prmtop','topology_sha256'), ('popc-smoke.inpcrd','coordinates_sha256')):
            path = directory/file
            if sha(path) != item[field]:
                raise ValueError('generated fixture identity mismatch')
            paths.append(path)
    pins = {str(p): sha(p) for p in paths}
    args.work_dir.mkdir(parents=True)
    cases = []
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', RAYON_NUM_THREADS='4')
    for item in generation['cases']:
        seed = item['seed']
        fixture = args.states/str(seed)
        output = args.work_dir/str(seed)
        output.mkdir()
        case = {'seed': seed, 'references': {}, 'arms': {}, 'passed': False}
        try:
            for accuracy in (1e-9, 1e-10):
                label = str(accuracy)
                file = output/('reference-'+label+'.txt')
                cmd = [sys.executable, str(WORKER), '--worker', '--fixture', str(fixture.resolve()),
                       '--output', str(file.resolve()), '--platform', 'Reference', '--accuracy', label]
                start = time.monotonic()
                proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=180)
                if proc.returncode:
                    raise RuntimeError(f'Reference {label}: {proc.stderr[-1000:]}')
                meta = json.loads(proc.stdout)
                if sha(file) != meta['forces_sha256']:
                    raise ValueError('reference output mismatch')
                case['references'][label] = {**meta, 'seconds': time.monotonic()-start}
            ref = case['references']['1e-10']
            ref_forces = np.loadtxt(output/'reference-1e-10.txt')
            ref9 = case['references']['1e-09']
            ref9_forces = np.loadtxt(output/'reference-1e-09.txt')
            case['reference_convergence'] = within(ref9['energy'], ref9_forces, ref['energy'], ref_forces)
            for name, binary in (('old', args.old_binary), ('revised', args.new_binary)):
                cmd = [str(binary.resolve()), str((fixture/'popc-smoke.prmtop').resolve()),
                       str((fixture/'popc-smoke.inpcrd').resolve()), '1e-5']
                start = time.monotonic()
                proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=180)
                path, stderr = output/(name+'.txt'), output/(name+'.stderr')
                path.write_text(proc.stdout); stderr.write_text(proc.stderr)
                if proc.returncode:
                    raise RuntimeError(f'{name}: {proc.stderr[-1000:]}')
                with path.open() as f:
                    tag, value = f.readline().split()
                    force = np.loadtxt(f)
                if tag != 'energy_kj_mol' or force.shape != ref_forces.shape or not np.all(np.isfinite(force)):
                    raise ValueError('invalid candidate output')
                comp = within(float(value), force, ref['energy'], ref_forces)
                comp['force_components_over_limit'] = int(np.count_nonzero(
                    np.abs(force-ref_forces) > 0.01+1e-4*np.abs(ref_forces)))
                case['arms'][name] = {'comparison': comp, 'parameters': proc.stderr.splitlines()[0],
                                      'seconds': time.monotonic()-start, 'stdout_sha256': sha(path),
                                      'stderr_sha256': sha(stderr)}
            c, r = case['arms']['revised']['comparison'], case['reference_convergence']
            case['passed'] = c['energy_passed'] and c['force_passed'] and r['energy_passed'] and r['force_passed']
        except (subprocess.TimeoutExpired, ValueError, RuntimeError) as error:
            case['failure'] = str(error)
        cases.append(case)
    if any(sha(Path(p)) != h for p, h in pins.items()):
        raise ValueError('inputs changed')
    report = {'schema_version': 1, 'kind': 'prospective-related-popc-revised-ewald',
              'status': 'passed' if all(x['passed'] for x in cases) else 'failed',
              'input_sha256': pins, 'cases': cases,
              'max_child_rss_kib': resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
              'limitations': 'Three small perturbations of one previously used state; fixed Amber inputs, no dynamics.'}
    with args.output.open('x') as f:
        json.dump(report, f, indent=2, allow_nan=False); f.write('\n')
    print(json.dumps(report, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
