#!/usr/bin/env python3
"""Run the separately specified 681-degree water ensemble investigation."""
import argparse
import json
import math
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time

import phase2
import phase2_ensemble
import phase2_momentum_convention

ROOT = phase2.ROOT
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE / 'local-internal-dof-ensemble-protocol-v1.json'
PILOT_PROTOCOL = GATE / 'local-internal-ensemble-pipeline-pilot-v3.json'
GRID = GATE / 'ensemble-reference-resource-followup-v4.json'
MOMENTUM_LIMIT = 1e-6
GAS_CONSTANT = .00831446261815324


def statistics(native, reference, settings):
    warmup, count, interval = settings['warmup_steps'], settings['sample_steps'], settings['sample_interval']
    if count % interval or warmup % interval:
        raise ValueError('sampling schedule is not divisible')
    expected_native = list(range(warmup + interval, warmup + count + 1, interval))
    expected_reference = list(range(0, warmup + count + 1, interval))
    if [row['step'] for row in native] != expected_native or [row['step'] for row in reference] != expected_reference:
        raise ValueError('native or reference sample schedule differs')
    selected = [row for row in reference if row['step'] > warmup]
    if len(selected) != len(native):
        raise ValueError('reference analysis window differs')
    source = {
        'gumol': {'temperature_k': [r['temperature_k'] for r in native],
                  'potential_kj_mol': [r['potential_kj_mol'] for r in native],
                  'volume_nm3': [r['volume_nm3'] for r in native],
                  'kinetic_kj_mol': [r['kinetic_kj_mol'] for r in native]},
        'reference': {'temperature_k': [r['internal_temperature_681_dof_k'] for r in selected],
                      'potential_kj_mol': [r['potential_kj_mol'] for r in selected],
                      'volume_nm3': [r['volume_nm3'] for r in selected],
                      'kinetic_kj_mol': [r['velocity_kinetic_kj_mol'] - r['translation_kinetic_kj_mol'] for r in selected]}}
    expected_mean = .5 * 681 * GAS_CONSTANT * settings['temperature_k']
    expected_variance = .5 * 681 * (GAS_CONSTANT * settings['temperature_k'])**2
    result = {}
    for engine, values in source.items():
        result[engine] = {key: phase2_ensemble.describe(series) for key, series in values.items()}
        kinetic = result[engine]['kinetic_kj_mol']
        result[engine]['kinetic_moment_ratios'] = {'mean': kinetic['mean'] / expected_mean,
                                                   'variance': kinetic['variance'] / expected_variance,
                                                   'degrees_of_freedom': 681}
    return result


def maximum_com_fraction(rows, total_field):
    fractions = []
    for row in rows:
        total = phase2.number(row[total_field], 'total kinetic energy')
        translation = phase2.number(row['translation_kinetic_kj_mol'], 'COM kinetic energy')
        if total <= 0 or translation > total:
            raise ValueError('undefined or invalid COM kinetic fraction')
        fractions.append(translation / total)
    if not fractions:
        raise ValueError('empty COM samples')
    return max(fractions)


def worker(args, protocol, grid):
    resource.setrlimit(resource.RLIMIT_AS, (4 * 1024**3,) * 2)
    dt, replica = args.dt, args.replica
    seeds = protocol['cases']['seed_triplets'][replica - 1]
    cases = protocol['cases']
    warmup = int(cases['warmup_ps'] * 1000 / dt)
    sample = int(cases['analyzed_ps'] * 1000 / dt)
    interval = int(cases['sample_interval_ps'] * 1000 / dt)
    settings = {'timestep_fs': float(dt), 'warmup_steps': warmup, 'sample_steps': sample,
                'sample_interval': interval, 'trial_interval': 25, 'volume_change_angstrom3': 100.0,
                'temperature_k': 303.15, 'csvr_relaxation_fs': 100.0,
                'velocity_seed': seeds[0], 'thermostat_seed': seeds[1], 'barostat_seed': seeds[2],
                'pme_spacing_angstrom': 0.25, 'lj_energy_shift': True, 'gpu': False}
    directory = args.output / f'{dt}fs-{replica}'
    case = {'timestep_fs': dt, 'replica': replica, 'seeds': seeds, 'status': 'running'}
    try:
        phase2.write_json(directory / 'settings.json', settings)
        command = [str(args.binary), str(args.fixture / 'tip3p.prmtop'), str(args.fixture / 'tip3p.inpcrd'),
                   str(directory / 'settings.json'), str(directory), '--internal-dof-momentum']
        case['native_command'] = command
        env = {**os.environ, 'RAYON_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
        started = time.monotonic()
        with (directory / 'native.stdout').open('x') as stdout, (directory / 'native.stderr').open('x') as stderr:
            result = subprocess.run(command, stdout=stdout, stderr=stderr, env=env, timeout=protocol['case_wall_seconds'], check=False)
        case.update(native_exit_code=result.returncode, native_elapsed_seconds=time.monotonic()-started)
        if result.returncode:
            raise RuntimeError('native case failed; see retained stderr')
        total = warmup + sample
        case['history'] = phase2.verify_history(directory / 'constraints.jsonl', total)
        if case['history']['constraint_count'] != 342:
            raise ValueError('native constraint count differs')
        capture = phase2.load_json((directory / 'capture.json').read_text())
        if capture['degrees_of_freedom'] != 681 or capture['completed_steps'] != total or [f['step'] for f in capture['checkpoints']] != [total*i//5 for i in range(1, 6)]:
            raise ValueError('native degrees or checkpoint schedule differs')
        native_samples = [phase2.load_json(line) for line in (directory / 'samples.jsonl').read_text().splitlines()]
        native_momentum = [phase2.load_json(line) for line in (directory / 'momentum.jsonl').read_text().splitlines()]
        if [r['step'] for r in native_momentum] != list(range(0, total + 1, interval)):
            raise ValueError('native momentum sample schedule differs')
        case['native_com_fraction_max'] = maximum_com_fraction(native_momentum, 'total_kinetic_kj_mol')
        case['native_fixed_state_reference'] = phase2_ensemble.numerical_checks(args.fixture, capture['checkpoints'], True, grid)
        projection, reference_checkpoints = {'steps': 0, 'maximum_pre_projection_kinetic_kj_mol': 0.0}, []
        reference_steps = tuple(total*i//5 for i in range(1, 6))
        started = time.monotonic()
        reference = phase2_momentum_convention.reference_run(args.fixture, dt, True, projection, seeds,
                                  'CPU', grid, total, interval, reference_steps, reference_checkpoints)
        case['reference_elapsed_seconds'] = time.monotonic()-started
        if projection['steps'] != total or [f['step'] for f in reference_checkpoints] != list(reference_steps):
            raise ValueError('reference projection or checkpoint schedule differs')
        phase2.write_json(directory / 'reference-samples.json', reference)
        phase2.write_json(directory / 'reference-checkpoints.json', reference_checkpoints)
        case['reference_com_fraction_max'] = maximum_com_fraction(reference, 'velocity_kinetic_kj_mol')
        case['reference_sampled_constraint_error_max'] = max(r['sampled_constraint_max_relative_error'] for r in reference)
        case['reference_fixed_state_reference'] = phase2_ensemble.numerical_checks(args.fixture, reference_checkpoints)
        case['projection'] = projection
        case['statistics'] = statistics(native_samples, reference, settings)
        case['output_sha256'] = {name: phase2.sha(directory / name) for name in
            ('settings.json', 'constraints.jsonl', 'samples.jsonl', 'momentum.jsonl', 'capture.json',
             'reference-samples.json', 'reference-checkpoints.json')}
        if not case['native_fixed_state_reference']['passed'] or not case['reference_fixed_state_reference']['passed']:
            case['status'] = 'reference_check_unresolved'
        elif max(case['native_com_fraction_max'], case['reference_com_fraction_max']) > MOMENTUM_LIMIT:
            case['status'] = 'momentum_screen_unresolved'
        else:
            case['status'] = 'completed'
    except Exception as error:
        case.update(status='failed_or_incomplete', error=str(error))
    phase2.write_json(directory / 'result.json', case)
    print(json.dumps({'timestep_fs': dt, 'replica': replica, 'status': case['status']}), flush=True)
    return 0 if case['status'] == 'completed' else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--preflight', type=Path, required=True)
    parser.add_argument('--pilot', type=Path, required=True)
    parser.add_argument('--checkpoint-pilot', type=Path, required=True)
    parser.add_argument('--previous-pipeline-pilot', type=Path)
    parser.add_argument('--pipeline-pilot', type=Path)
    parser.add_argument('--popc-refinement', type=Path)
    parser.add_argument('--walp-refinement', type=Path)
    parser.add_argument('--walp-continuous', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--mode', choices=['investigation', 'pilot'], default='investigation')
    parser.add_argument('--worker', action='store_true')
    parser.add_argument('--dt', type=int, choices=[1, 2])
    parser.add_argument('--replica', type=int, choices=[1, 2, 3])
    args = parser.parse_args()
    for name in ('binary', 'fixture', 'preflight', 'pilot', 'checkpoint_pilot', 'output'):
        setattr(args, name, getattr(args, name).resolve())
    protocol_path = PILOT_PROTOCOL if args.mode == 'pilot' else PROTOCOL
    protocol = phase2.load_json(protocol_path.read_text())
    grid = phase2.load_json(GRID.read_text())
    if protocol['parallel_workers'] != len(protocol['cases']['seed_triplets']) or protocol['case_wall_seconds'] not in (600, 3600):
        raise ValueError('unsupported prospective worker plan')
    if args.worker:
        if args.dt is None or args.replica is None:
            raise ValueError('worker requires timestep and replica')
        return worker(args, protocol, grid)
    if args.dt is not None or args.replica is not None:
        raise ValueError('timestep and replica are reserved for workers')
    extra_manifests = []
    if args.mode == 'pilot':
        if args.previous_pipeline_pilot is None:
            raise ValueError('the previous bounded pipeline pilot is required')
        previous_path = args.previous_pipeline_pilot.resolve() / 'manifest.json'
        if phase2.sha(previous_path) != protocol['previous_pilot_manifest_sha256'] or phase2.load_json(previous_path.read_text())['status'] != 'bounded_pipeline_pilot_passed':
            raise ValueError('the previous pipeline pilot differs or did not pass')
        extra_manifests.append(previous_path)
    else:
        if any(path is None for path in (args.pipeline_pilot, args.popc_refinement, args.walp_refinement, args.walp_continuous)):
            raise ValueError('a matching pipeline pilot, both closed refinements and the closed WALP follow-up are required')
        pilot_path = args.pipeline_pilot.resolve() / 'manifest.json'
        if phase2.sha(pilot_path) != protocol['pipeline_pilot_manifest_sha256']:
            raise ValueError('pipeline pilot manifest differs')
        pilot = phase2.load_json(pilot_path.read_text())
        if pilot['status'] != 'bounded_pipeline_pilot_passed':
            raise ValueError('pipeline pilot did not pass')
        if any(phase2.sha(path) != digest for path, digest in pilot['source_sha256'].items()):
            raise ValueError('a source or input differs from the tested pipeline pilot')
        extra_manifests.append(pilot_path)
        for kind, path in (('popc', args.popc_refinement), ('walp', args.walp_refinement)):
            manifest_path = path.resolve() / 'manifest.json'
            refinement = phase2.load_json(manifest_path.read_text())
            local_protocol = GATE / f'local-{kind}-refinement-protocol-v1.json'
            refinement_plan = phase2.load_json(local_protocol.read_text())
            if (refinement.get('kind') != kind or refinement.get('status') not in
                    ('constrained_minimization_screens_passed', 'minimization_unresolved', 'failed_or_incomplete') or
                    refinement.get('source_sha256', {}).get(str(local_protocol)) != phase2.sha(local_protocol) or
                    refinement_plan['prior_manifest_sha256'] not in refinement.get('source_sha256', {}).values()):
                raise ValueError(f'{kind} refinement is not the expected closed attempt')
            extra_manifests.extend([manifest_path, local_protocol])
        continuous_path = args.walp_continuous.resolve() / 'manifest.json'
        continuous = phase2.load_json(continuous_path.read_text())
        continuous_plan = GATE / 'local-walp-continuous-refinement-v1.json'
        continuous_settings = phase2.load_json(continuous_plan.read_text())
        if (continuous.get('kind') != 'walp' or continuous.get('status') not in
                ('constrained_minimization_screens_passed', 'minimization_unresolved', 'failed_or_incomplete') or
                continuous.get('source_sha256', {}).get(str(continuous_plan)) != phase2.sha(continuous_plan) or
                continuous_settings['prior_manifest_sha256'] not in continuous.get('source_sha256', {}).values()):
            raise ValueError('WALP optimizer follow-up is not the expected closed attempt')
        extra_manifests.extend([continuous_path, continuous_plan])
    for path, key, status in ((args.fixture / 'manifest.json', 'fixture_manifest_sha256', 'prepared-engineering-fixture'),
                              (args.preflight / 'manifest.json', 'preflight_manifest_sha256', 'retained_state_cpu96_comparison_passed'),
                              (args.pilot / 'manifest.json', 'pilot_manifest_sha256', 'bounded_cpu96_reference_pilot_completed'),
                              (args.checkpoint_pilot / 'manifest.json', 'reference_checkpoint_pilot_sha256', 'reference_checkpoint_pilot_passed')):
        if phase2.sha(path) != protocol[key] or phase2.load_json(path.read_text())['status'] != status:
            raise ValueError(f'prerequisite differs or is incomplete: {path}')
    fixture_manifest = phase2.load_json((args.fixture / 'manifest.json').read_text())
    for name, digest in fixture_manifest['output_sha256'].items():
        if phase2.sha(args.fixture / name) != digest:
            raise ValueError(f'fixture changed: {name}')
    if grid['reference_pme_grid'] != [96, 96, 96] or grid['reference_pme_alpha_per_nm'] != 6.393:
        raise ValueError('reference grid differs')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml'
    if phase2.sha(xml) != fixture_manifest['force_field_xml_sha256']:
        raise ValueError('reference XML changed')
    args.output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_ensemble.py',
             ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             ROOT / 'scripts/phase2_momentum_convention.py', ROOT / 'examples/phase2_ensemble.rs',
             protocol_path, GRID, phase2.PROFILE, xml, args.binary, args.fixture / 'manifest.json',
             args.fixture / 'tip3p.prmtop', args.fixture / 'tip3p.inpcrd', args.fixture / 'tip3p.pdb',
             args.preflight / 'manifest.json', args.pilot / 'manifest.json', args.checkpoint_pilot / 'manifest.json']
    files.extend(extra_manifests)
    pins = phase2.snapshot_sources(files, args.output)
    git = lambda *parts: subprocess.check_output(['git', '-C', str(ROOT), *parts])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    (args.output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'running', 'source_sha256': pins, 'source_commit': commit,
              'tracked_diff_sha256': phase2.sha(args.output / 'tracked.patch'), 'reference_versions': versions,
              'scope': protocol['interpretation'], 'cases': []}
    phase2.write_json(args.output / 'launch.json', report)
    env = {**os.environ, 'RAYON_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
    active = {}
    def interrupted(signum, _frame):
        raise InterruptedError(f'controller received signal {signum}')
    signal.signal(signal.SIGTERM, interrupted)
    signal.signal(signal.SIGINT, interrupted)
    try:
        for dt in protocol['cases']['timestep_fs']:
            for replica in range(1, len(protocol['cases']['seed_triplets']) + 1):
                directory = args.output / f'{dt}fs-{replica}'
                directory.mkdir()
                command = [sys.executable, str(Path(__file__).resolve()), '--worker', '--mode', args.mode, '--dt', str(dt),
                           '--replica', str(replica), '--binary', str(args.binary), '--fixture', str(args.fixture),
                           '--preflight', str(args.preflight), '--pilot', str(args.pilot),
                           '--checkpoint-pilot', str(args.checkpoint_pilot), '--output', str(args.output)]
                stdout, stderr = (directory / 'worker.stdout').open('x'), (directory / 'worker.stderr').open('x')
                child = subprocess.Popen(command, stdout=stdout, stderr=stderr, env=env, start_new_session=True)
                active[child.pid] = {'child': child, 'stdout': stdout, 'stderr': stderr,
                                     'directory': directory, 'started': time.monotonic(),
                                     'timestep_fs': dt, 'replica': replica}
            while active:
                for pid, item in list(active.items()):
                    done, status, usage = os.wait4(pid, os.WNOHANG)
                    timed_out = False
                    if not done and time.monotonic() - item['started'] >= protocol['case_wall_seconds']:
                        try:
                            os.killpg(pid, signal.SIGKILL)
                        except ProcessLookupError:
                            pass
                        done, status, usage = os.wait4(pid, 0)
                        timed_out = True
                    if not done:
                        continue
                    item['child'].returncode = os.waitstatus_to_exitcode(status)
                    item['stdout'].close()
                    item['stderr'].close()
                    result_path = item['directory'] / 'result.json'
                    case = phase2.load_json(result_path.read_text()) if result_path.exists() else {
                        'timestep_fs': item['timestep_fs'], 'replica': item['replica'], 'status': 'failed_or_incomplete'}
                    case['worker_exit_code'] = item['child'].returncode
                    case['worker_timed_out'] = timed_out
                    case['worker_elapsed_seconds'] = time.monotonic() - item['started']
                    case['peak_worker_rss_kib'] = usage.ru_maxrss
                    report['cases'].append(case)
                    with (args.output / 'events.jsonl').open('a') as stream:
                        stream.write(json.dumps({'timestep_fs': item['timestep_fs'], 'replica': item['replica'],
                                                 'status': case['status'], 'exit_code': item['child'].returncode,
                                                 'timed_out': timed_out}, allow_nan=False) + '\n')
                        stream.flush()
                        os.fsync(stream.fileno())
                    print(f"{item['timestep_fs']} fs replica {item['replica']}: {case['status']}", flush=True)
                    del active[pid]
                if active:
                    time.sleep(.2)
        if any(phase2.sha(path) != digest for path, digest in pins.items()) or git('rev-parse', 'HEAD').decode().strip() != commit:
            raise ValueError('pinned source, input or HEAD changed during investigation')
        if not all(c['status'] == 'completed' and c['worker_exit_code'] == 0 and not c['worker_timed_out'] for c in report['cases']):
            report['status'] = 'failed_or_incomplete'
        elif args.mode == 'pilot':
            report['status'] = 'bounded_pipeline_pilot_passed'
        else:
            report['ensemble_assessment'] = phase2_ensemble.compare_replicas(report['cases'])
            if all(x['status'] == 'engineering_screen_passed' for x in report['ensemble_assessment'].values()):
                report['status'] = 'engineering_screens_passed_qualification_open'
            else:
                report['status'] = 'completed_engineering_investigation_ensemble_unresolved'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    finally:
        for pid, item in active.items():
            try:
                os.killpg(pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            try:
                os.wait4(pid, 0)
            except ChildProcessError:
                pass
            item['stdout'].close()
            item['stderr'].close()
    phase2.write_json(args.output / 'manifest.json', report)
    print(f"{report['status']}: {args.output / 'manifest.json'}")
    return 0 if report['status'] != 'failed_or_incomplete' else 1


if __name__ == '__main__':
    raise SystemExit(main())
