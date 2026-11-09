#!/usr/bin/env python3
"""Run and independently check fresh bounded NVE captures without historical paths."""
import argparse
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import phase2

ROOT = phase2.ROOT
RESEARCH = ROOT / 'research-results/20261030-sod3-cxcr4'


def limit_memory():
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))


def worker(fixture, captures, timestep):
    sys.path.insert(0, str(RESEARCH))
    import validate_tip3p_nve as reference
    reference.ref.FIXTURE = fixture
    reference.CAPTURES = captures
    reference.worker(timestep)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--binary', type=Path)
    parser.add_argument('--reference-worker', type=int, choices=(1, 2))
    args = parser.parse_args()
    args.fixture, args.output = args.fixture.resolve(), args.output.resolve()
    if args.reference_worker:
        limit_memory()
        worker(args.fixture, args.output, args.reference_worker)
        return 0
    if args.binary is None:
        parser.error('--binary is required for captures')
    binary = args.binary.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'cases': [],
              'scope': 'Fresh 114-water fixed-volume engineering checks, not pressure or ensemble validation'}
    try:
        fixture = phase2.load_json((args.fixture / 'manifest.json').read_text())
        if fixture.get('status') != 'prepared-engineering-fixture':
            raise ValueError('fixture preparation has not passed')
        for name, digest in fixture['output_sha256'].items():
            if phase2.sha(args.fixture / name) != digest:
                raise ValueError(f'fixture input changed: {name}')
        profile = phase2.load_json(phase2.PROFILE.read_text())
        phase2.versions(profile)
        if fixture['profile_sha256'] != phase2.sha(phase2.PROFILE):
            raise ValueError('fixture profile differs from current validation profile')
        # This example deliberately retains the existing prospective NVE protocol.
        # Its initial seed is 20261110 and projected temperature is 303.15 K.
        if profile['water_fixture']['bounded_steps'] != 5000 or profile['water_fixture']['timestep_fs'] != [1., 2.]:
            raise ValueError('profile does not match the bounded NVE example')
        files = [Path(__file__).resolve(), Path(phase2.__file__).resolve(), phase2.PROFILE,
                 binary, args.fixture / 'manifest.json',
                 ROOT / 'examples/phase2_tip3p_nve.rs', ROOT / 'Cargo.lock',
                 RESEARCH / 'validate_tip3p_nve.py', RESEARCH / 'validate_tip3p_trajectory.py',
                 RESEARCH / 'tip3p_nve_energy.py',
                 RESEARCH / 'gates/20261109/phase-02-engine/TIP3P_NVE_PROTOCOL.md']
        report['input_sha256'] = phase2.snapshot_sources(files, args.output)
        report['effective_nve_settings'] = {'velocity_seed': 20261110, 'temperature_k': 303.15,
            'note': 'The linked original NVE protocol fixes this independent seed; the general candidate profile velocity seed does not override it.'}
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        for timestep in (1, 2):
            capture = args.output / f'{timestep}fs.json'
            history = args.output / f'{timestep}fs.constraints.jsonl'
            command = [str(binary), str(args.fixture / 'tip3p.prmtop'),
                       str(args.fixture / 'tip3p.inpcrd'), str(timestep), str(history)]
            case = {'timestep_fs': timestep, 'status': 'failed', 'command': command}
            report['cases'].append(case)
            start = time.monotonic()
            with capture.open('x') as out, (args.output / f'{timestep}fs.capture.stderr').open('x') as err:
                process = subprocess.run(command, stdout=out, stderr=err, env=env,
                                         preexec_fn=limit_memory, timeout=300, check=False)
            case['capture_seconds'] = time.monotonic() - start
            if process.returncode:
                raise ValueError(f'{timestep} fs capture failed with exit {process.returncode}')
            case['constraint_history'] = phase2.verify_history(history, 5000)
            command = [sys.executable, str(Path(__file__).resolve()), '--fixture', str(args.fixture),
                       '--output', str(args.output), '--reference-worker', str(timestep)]
            start = time.monotonic()
            reference = subprocess.run(command, capture_output=True, text=True, env=env, timeout=180, check=False)
            (args.output / f'{timestep}fs.reference.stderr').write_text(reference.stderr)
            case['reference_seconds'] = time.monotonic() - start
            if reference.returncode:
                raise ValueError(f'{timestep} fs reference failed: {reference.stderr[-2000:]}')
            case['independent_reference'] = phase2.load_json(reference.stdout)
            case['capture_sha256'] = phase2.sha(capture)
            if not case['independent_reference']['passed']:
                raise ValueError(f'{timestep} fs independent energy/force comparison failed')
            case['status'] = 'passed'
        if any(phase2.sha(p) != report['input_sha256'][str(p)] for p in files):
            raise ValueError('input changed during validation')
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(args.output / 'manifest.json', report)
    print(json.dumps(report, allow_nan=False))
    return int(report['status'] != 'passed')


if __name__ == '__main__':
    raise SystemExit(main())
