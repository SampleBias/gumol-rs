#!/usr/bin/env python3
"""Reassess unchanged long native trajectories with a finer CPU reference."""
import argparse
import ast
import concurrent.futures
import json
import os
from pathlib import Path
import resource
import sys
import time

import phase2
import phase2_ensemble as ensemble
from phase2_molecular_npt import capture_process

PROTOCOL = ensemble.PROTOCOL.with_name('longer-ensemble-protocol-v3.json')
FOLLOWUP = ensemble.PROTOCOL.with_name('ensemble-reference-resource-followup-v3.json')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--native-attempt', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--worker', action='store_true')
    parser.add_argument('--settings', type=Path)
    args = parser.parse_args()
    args.fixture = args.fixture.resolve()
    args.native_attempt = args.native_attempt.resolve()
    args.output = args.output.resolve()
    followup = phase2.load_json(FOLLOWUP.read_text())
    if args.worker:
        resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3,) * 2)
        config = phase2.load_json(args.settings.read_text())
        print(json.dumps(ensemble.reference_run(args.fixture, config, args.output, followup), allow_nan=False))
        return 0
    args.output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'cases': [],
              'native_reuse': str(args.native_attempt),
              'scope': 'CPU ensemble engineering investigation. No new GPU ensemble acceptance or membrane equilibration claim.'}
    try:
        protocol = phase2.load_json(PROTOCOL.read_text())
        files = [Path(__file__).resolve(), Path(ensemble.__file__).resolve(), Path(phase2.__file__).resolve(),
                 PROTOCOL, FOLLOWUP, phase2.ROOT / 'scripts/phase2_molecular_npt.py',
                 args.fixture / 'manifest.json', args.fixture / 'tip3p.prmtop',
                 args.fixture / 'tip3p.inpcrd', args.fixture / 'tip3p.pdb']
        pins = phase2.snapshot_sources(files, args.output)
        report['input_sha256'] = pins
        # Read the immutable source-hash map saved by the still-running producer.
        saved = list((args.native_attempt / 'sources').glob('*/manifest.json'))
        producers = [phase2.load_json(p.read_text()) for p in saved]
        producer = next(p for p in producers if p.get('status') == 'passed' and 'input_sha256' in p)
        # The preflight pins the exact native binary and model; the ongoing
        # producer also archives all later execution sources under their hashes.
        producer_pins = producer['input_sha256']
        reference_script = str(Path(ensemble.__file__).resolve())
        if any(phase2.sha(Path(p)) != digest for p, digest in producer_pins.items() if p != reference_script):
            raise ValueError('native preflight source or executable changed')
        old_script = args.native_attempt.parent / 'ensemble-cpu-extension-preflight-1/sources' / producer_pins[reference_script] / 'phase2_ensemble.py'
        old_tree = ast.parse(old_script.read_text())
        new_tree = ast.parse(Path(reference_script).read_text())
        for name in ('reference_system', 'evaluate', 'numerical_checks', 'settings'):
            old = next(n for n in old_tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
            new = next(n for n in new_tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
            if ast.dump(old) != ast.dump(new):
                raise ValueError('preflight numerical functions changed')
        report['preflight_instrumentation_followup'] = {
            'prior_script_sha256': producer_pins[reference_script],
            'execution_script_sha256': phase2.sha(Path(reference_script)),
            'scope': 'Reference checkpoint recording was added after the original preflight. Numerical evaluator, reference model and native settings functions are AST-identical. The current functions are revalidated on all 30 frozen states below.'}
        report['native_preflight_input_sha256'] = producer_pins
        native_paths = [phase2.ROOT / p for p in (
            'scripts/phase2_ensemble_extension.py', 'scripts/phase2_ensemble.py',
            'scripts/phase2.py', 'scripts/phase2_molecular_npt.py',
            'examples/phase2_ensemble.rs', 'gumol-input/src/amber.rs',
            'gumol-core/src/energy/global/pme.rs', 'gumol-core/src/energy/global/ewald.rs',
            'gumol-core/src/energy/global/mod.rs', 'gumol-gpu/src/coulomb.rs',
            'gumol-gpu/src/lib.rs', 'gumol-sim/src/md/monte_carlo_barostat.rs',
            'gumol-sim/src/md/molecular_dynamics.rs')]
        native_paths.extend([PROTOCOL, ensemble.PROTOCOL,
                             ensemble.PROTOCOL.with_name('ensemble-reference-resource-followup-v2.json')])
        native_pins = {str(p): phase2.sha(p) for p in native_paths}
        for path, digest in native_pins.items():
            archived = args.native_attempt / 'sources' / digest / Path(path).name
            if not archived.is_file() or phase2.sha(archived) != digest:
                raise ValueError('native execution source differs from archived producer')
        report['native_execution_input_sha256'] = native_pins
        holdout = phase2.ROOT / 'dev_archive/generated/phase2-build/longer-ensemble-reference-2'
        frames = []
        frozen = {}
        for dt in (1, 2):
            for replica in (1, 2, 3):
                path = holdout / f'{dt}fs-{replica}' / 'capture.json'
                frozen[str(path)] = phase2.sha(path)
                frames.extend(phase2.load_json(path.read_text())['checkpoints'])
        if len(frames) != 30:
            raise ValueError('expected 30 frozen numerical holdouts')
        report['holdout_sha256'] = frozen
        report['numerical_preflight'] = ensemble.numerical_checks(args.fixture, frames, True, followup)
        phase2.write_json(args.output / 'preflight.json', report['numerical_preflight'])
        if not report['numerical_preflight']['passed']:
            raise ValueError('finer reference failed frozen numerical holdouts')
        print(json.dumps({'preflight': 'passed', 'holdouts': 30}), flush=True)
        jobs = []
        for dt in protocol['timestep_fs']:
            for replica, seeds in enumerate(protocol['seed_triplets'], 1):
                source = args.native_attempt / f'{dt}fs-{replica}'
                config = ensemble.settings(protocol, dt, seeds, False)
                if phase2.load_json((source / 'settings.json').read_text()) != config:
                    raise ValueError('native reuse settings differ')
                directory = args.output / source.name
                directory.mkdir()
                phase2.write_json(directory / 'settings.json', config)
                jobs.append((dt, replica, source, directory, config))
        env = dict(os.environ, RAYON_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')

        def execute(job):
            dt, replica, source, directory, config = job
            command = [sys.executable, str(Path(__file__).resolve()), '--fixture', str(args.fixture),
                       '--native-attempt', str(args.native_attempt), '--output', str(directory),
                       '--worker', '--settings', str(directory / 'settings.json')]
            start = time.monotonic()
            with (directory / 'reference.stdout').open('x') as out, (directory / 'reference.stderr').open('x') as err:
                code, rss = capture_process(command, out, err, env, followup['reference_wall_limit_seconds'],
                                            False, apply_cpu_address_limit=False)
            result = {'exit_code': code, 'wall_seconds': time.monotonic() - start, 'peak_rss_kib': rss}
            phase2.write_json(directory / 'reference-process.json', result)
            print(json.dumps({'case': directory.name, 'reference_process': result}), flush=True)
            return result

        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
            futures = [pool.submit(execute, job) for job in jobs]
            for job, future in zip(jobs, futures):
                dt, replica, source, directory, config = job
                case = {'timestep_fs': dt, 'replica': replica, 'status': 'failed', 'native_backend': 'cpu'}
                report['cases'].append(case)
                case['reference_process'] = future.result()
                if case['reference_process']['exit_code']:
                    case['failure'] = 'reference process failed'
                    continue
                deadline = time.monotonic() + 6 * 3600
                while not (source / 'capture-process.json').exists():
                    if time.monotonic() > deadline:
                        raise TimeoutError('native producer did not finish within bounded reuse wait')
                    time.sleep(5)
                case['native_process'] = phase2.load_json((source / 'capture-process.json').read_text())
                if case['native_process']['exit_code']:
                    case['failure'] = 'native process failed'
                    continue
                capture = phase2.load_json((source / 'capture.json').read_text())
                total = config['warmup_steps'] + config['sample_steps']
                if capture['completed_steps'] != total or capture['device'] is not None:
                    raise ValueError('native reuse incomplete or backend differs')
                case['geometry_history'] = phase2.verify_history(source / 'constraints.jsonl', total)
                case['native_checkpoints'] = ensemble.numerical_checks(args.fixture, capture['checkpoints'])
                case['reference'] = phase2.load_json((directory / 'reference.stdout').read_text())
                case['reference_checkpoints'] = ensemble.numerical_checks(args.fixture, phase2.load_json((directory / 'reference-checkpoints.json').read_text()))
                case['numerical_checks_passed'] = (case['native_checkpoints']['passed'] and case['reference_checkpoints']['passed']
                                                    and case['reference']['sampled_geometry_error'] <= 1e-4)
                # Link exact completed native bytes. Original raw outputs remain
                # in the producer directory and are never rewritten.
                for name in ('samples.jsonl', 'constraints.jsonl', 'capture.json'):
                    (directory / name).symlink_to(source / name)
                case['native_output_sha256'] = {p.name: phase2.sha(p) for p in source.iterdir() if p.is_file()}
                case['statistics'] = ensemble.analyze_case(directory, config)
                case['status'] = 'completed' if case['numerical_checks_passed'] else 'unresolved_numerical_screen'
                case['output_sha256'] = {p.name: phase2.sha(p) for p in directory.iterdir() if p.is_file()}
                phase2.write_json(directory / 'result.json', case)
                phase2.write_json(args.output / f'progress-{directory.name}.json', case)
                print(json.dumps({'case': directory.name, 'status': case['status']}), flush=True)
        if any(phase2.sha(p) != pins[str(p)] for p in files):
            raise ValueError('reference sources or fixture changed')
        if any(phase2.sha(Path(p)) != digest for p, digest in producer_pins.items() if p != reference_script):
            raise ValueError('native preflight source or executable changed')
        if any(phase2.sha(Path(p)) != digest for p, digest in native_pins.items()):
            raise ValueError('native execution source changed')
        report['ensemble_assessment'] = ensemble.compare_replicas(report['cases'])
        report['status'] = 'completed_engineering_investigation'
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(args.output / 'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'ensemble_assessment')}, allow_nan=False))
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
