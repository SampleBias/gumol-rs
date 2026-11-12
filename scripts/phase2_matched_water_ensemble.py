#!/usr/bin/env python3
"""Run bounded matched-COM water pilots or a replicated ensemble investigation."""
import argparse
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time

import phase2
import phase2_ensemble
import phase2_internal_ensemble
import phase2_matched_water_reference

ROOT = phase2.ROOT
RECOVERY = ROOT/'dev_archive/generated/phase2-recovery-20261110'
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE/'matched-water-ensemble-protocol-v1.json'
GRID = GATE/'ensemble-reference-resource-followup-v4.json'
FIXTURE = RECOVERY/'water-fixture'
PREFLIGHT = RECOVERY/'water-pme-preflight/manifest.json'
PRIOR = RECOVERY/'long-ensemble/manifest.json'
BINARY = ROOT/'target/release/examples/phase2_ensemble'
PILOT = RECOVERY/'matched-water-ensemble-pilot-v1'
MOMENTUM_LIMIT = 1e-6


def prerequisites(protocol):
    for path, key, status in ((FIXTURE/'manifest.json', 'fixture_manifest_sha256', 'prepared-engineering-fixture'),
                              (PREFLIGHT, 'pme_preflight_manifest_sha256', 'retained_recovery_state_cpu96_comparison_passed'),
                              (PRIOR, 'prior_ensemble_manifest_sha256', 'completed_engineering_investigation_ensemble_unresolved')):
        if phase2.sha(path) != protocol[key] or phase2.load_json(path.read_text())['status'] != status:
            raise ValueError(f'prerequisite differs or did not pass: {path}')
    fixture = phase2.load_json((FIXTURE/'manifest.json').read_text())
    for name, digest in fixture['output_sha256'].items():
        if phase2.sha(FIXTURE/name) != digest:
            raise ValueError(f'fixture input changed: {name}')
    grid = phase2.load_json(GRID.read_text())
    if (grid['reference_pme_grid'] != protocol['reference_pme_grid']
            or grid['reference_pme_alpha_per_nm'] != protocol['reference_pme_alpha_per_nm']):
        raise ValueError('reference PME settings differ')
    return fixture, grid


def native_settings(plan, dt, seeds, pressure):
    warmup = int(plan['warmup_ps']*1000/dt)
    sample = int(plan['analyzed_ps']*1000/dt)
    interval = int(plan['sample_interval_ps']*1000/dt)
    if min(sample, interval) <= 0 or warmup % interval or sample % interval:
        raise ValueError('invalid water sampling schedule')
    total = warmup+sample
    return {'timestep_fs': float(dt), 'warmup_steps': warmup, 'sample_steps': sample,
            'sample_interval': interval, 'trial_interval': 25 if pressure else total+1,
            'volume_change_angstrom3': 100., 'temperature_k': 303.15, 'csvr_relaxation_fs': 100.,
            'velocity_seed': seeds[0], 'thermostat_seed': seeds[1], 'barostat_seed': seeds[2],
            'pme_spacing_angstrom': .25, 'lj_energy_shift': True, 'gpu': False}


def run_native(directory, settings, timeout):
    directory.mkdir()
    phase2.write_json(directory/'settings.json', settings)
    command = [str(BINARY), str(FIXTURE/'tip3p.prmtop'), str(FIXTURE/'tip3p.inpcrd'),
               str(directory/'settings.json'), str(directory), '--matched-com']
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    started = time.monotonic()
    with (directory/'native.stdout').open('x') as stdout, (directory/'native.stderr').open('x') as stderr:
        process = subprocess.run(command, stdout=stdout, stderr=stderr, env=env, timeout=timeout)
    elapsed = time.monotonic()-started
    phase2.write_json(directory/'native-process.json', {'exit_code': process.returncode, 'wall_seconds': elapsed})
    if process.returncode:
        raise ValueError(f'{directory.name} native worker exited {process.returncode}')
    total = settings['warmup_steps']+settings['sample_steps']
    geometry = phase2.verify_history(directory/'constraints.jsonl', total)
    capture = phase2.load_json((directory/'capture.json').read_text())
    expected = [total*i//5 for i in range(1, 6)]
    if (geometry['constraint_count'] != 342 or capture['completed_steps'] != total
            or capture['degrees_of_freedom'] != 681
            or capture.get('momentum_projection') != 'mass-weighted-after-each-step'
            or [x['step'] for x in capture['checkpoints']] != expected):
        raise ValueError('native run identity, projection or checkpoints differ')
    samples = [phase2.load_json(line) for line in (directory/'samples.jsonl').read_text().splitlines()]
    momentum = [phase2.load_json(line) for line in (directory/'momentum.jsonl').read_text().splitlines()]
    if [r['step'] for r in momentum] != list(range(0, total+1, settings['sample_interval'])):
        raise ValueError('native momentum sample schedule differs')
    fraction = phase2_internal_ensemble.maximum_com_fraction(momentum, 'total_kinetic_kj_mol')
    return {'capture': capture, 'geometry': geometry, 'samples': samples, 'momentum': momentum,
            'max_com_fraction': fraction, 'elapsed_seconds': elapsed}


def worker(args, protocol, grid):
    memory = protocol['resources']['address_limit_bytes']
    resource.setrlimit(resource.RLIMIT_AS, (memory, memory))
    plan = protocol[args.mode]
    seeds = plan['seed_triplets'][args.replica-1]
    directory = args.output/f'{args.dt}fs-{args.replica}'
    case = {'timestep_fs': args.dt, 'replica': args.replica, 'seeds': seeds, 'status': 'failed_or_incomplete'}
    try:
        settings = native_settings(plan, args.dt, seeds, True)
        native = run_native(directory/'pressure', settings, plan['case_wall_seconds'])
        capture, total = native['capture'], settings['warmup_steps']+settings['sample_steps']
        if capture['trial_count'] != total//25:
            raise ValueError('pressure trial schedule differs')
        case['native_geometry'] = native['geometry']
        case['native_com_fraction_max'] = native['max_com_fraction']
        case['native_elapsed_seconds'] = native['elapsed_seconds']
        case['pressure_cost'] = {'trial_count': capture['trial_count'], 'accepted_trials': capture['accepted_trials'],
                                 'integration_loop_wall_seconds': capture['integration_loop_wall_seconds']}
        case['native_fixed_state_reference'] = phase2_ensemble.numerical_checks(FIXTURE, capture['checkpoints'], True, grid)
        if args.mode == 'pilot':
            no_pressure_settings = native_settings(plan, args.dt, seeds, False)
            control = run_native(directory/'no-pressure', no_pressure_settings, plan['case_wall_seconds'])
            if control['capture']['trial_count'] != 0:
                raise ValueError('no-pressure cost control attempted a trial')
            control_checks = phase2_ensemble.numerical_checks(FIXTURE, control['capture']['checkpoints'], True, grid)
            case['no_pressure_control'] = {'geometry': control['geometry'], 'com_fraction_max': control['max_com_fraction'],
                                           'fixed_state_reference': control_checks,
                                           'elapsed_seconds': control['elapsed_seconds'],
                                           'integration_loop_wall_seconds': control['capture']['integration_loop_wall_seconds'],
                                           'trial_count': 0}
            a = case['pressure_cost']['integration_loop_wall_seconds']
            b = case['no_pressure_control']['integration_loop_wall_seconds']
            if a <= 0 or b <= 0:
                raise ValueError('invalid pilot timing')
            case['pressure_cost']['pressure_to_no_trial_loop_ratio'] = a/b
        interval = settings['sample_interval']
        checkpoint_steps = tuple(total*i//5 for i in range(1, 6))
        started = time.monotonic()
        reference, checkpoints, projection = phase2_matched_water_reference.reference_run(
            FIXTURE, args.dt, seeds, grid, total, interval, checkpoint_steps, directory/'reference-progress.jsonl')
        case['reference_elapsed_seconds'] = time.monotonic()-started
        phase2.write_json(directory/'reference-samples.json', reference)
        phase2.write_json(directory/'reference-checkpoints.json', checkpoints)
        case['reference_com_fraction_max'] = phase2_internal_ensemble.maximum_com_fraction(reference, 'velocity_kinetic_kj_mol')
        case['reference_sampled_constraint_error_max'] = max(x['sampled_constraint_max_relative_error'] for x in reference)
        case['reference_fixed_state_reference'] = phase2_ensemble.numerical_checks(FIXTURE, checkpoints)
        case['projection'] = projection
        case['statistics'] = phase2_internal_ensemble.statistics(native['samples'], reference, settings)
        controls_ok = (args.mode != 'pilot' or (case['no_pressure_control']['fixed_state_reference']['passed']
                       and case['no_pressure_control']['com_fraction_max'] <= MOMENTUM_LIMIT))
        if (case['native_fixed_state_reference']['passed'] and case['reference_fixed_state_reference']['passed']
                and case['native_com_fraction_max'] <= MOMENTUM_LIMIT
                and case['reference_com_fraction_max'] <= MOMENTUM_LIMIT and controls_ok):
            case['status'] = 'completed'
        else:
            case['status'] = 'numerical_or_momentum_screens_unresolved'
        files = [directory/'reference-progress.jsonl', directory/'reference-samples.json',
                 directory/'reference-checkpoints.json']
        for name in ('pressure',) + (('no-pressure',) if args.mode == 'pilot' else ()):
            files.extend(directory/name/file for file in ('settings.json', 'constraints.jsonl', 'samples.jsonl',
                         'momentum.jsonl', 'capture.json', 'native-process.json', 'native.stdout', 'native.stderr'))
        case['output_sha256'] = {str(p.relative_to(directory)): phase2.sha(p) for p in files}
    except Exception as error:
        case['error'] = str(error)
    phase2.write_json(directory/'result.json', case)
    print(json.dumps({'timestep_fs': args.dt, 'replica': args.replica, 'status': case['status'],
                      'error': case.get('error')}), flush=True)
    return int(case['status'] != 'completed')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=['pilot', 'investigation'], required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--worker', action='store_true')
    parser.add_argument('--dt', type=int, choices=[1, 2])
    parser.add_argument('--replica', type=int, choices=[1, 2, 3])
    args = parser.parse_args()
    args.output = args.output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    fixture, grid = prerequisites(protocol)
    plan = protocol[args.mode]
    if (protocol['schema_version'] != 1 or protocol['timestep_fs'] != [1, 2]
            or not 1 <= plan['parallel_workers'] <= protocol['resources']['max_parallel_workers']
            or not 1 <= len(plan['seed_triplets']) <= 3 or plan['case_wall_seconds'] <= 0):
        raise ValueError('invalid frozen water protocol')
    if args.worker:
        if args.dt not in (1, 2) or not args.replica or args.replica > len(plan['seed_triplets']):
            raise ValueError('invalid worker identity')
        return worker(args, protocol, grid)
    if args.dt is not None or args.replica is not None:
        raise ValueError('worker arguments cannot be used with controller')
    pilot_manifest = PILOT/'manifest.json'
    if args.mode == 'investigation':
        pilot = phase2.load_json(pilot_manifest.read_text())
        if pilot['status'] != 'matched_water_pipeline_pilot_passed':
            raise ValueError('matched pipeline pilot did not pass')
        for path, digest in pilot['input_sha256'].items():
            if phase2.sha(path) != digest:
                raise ValueError(f'pilot source or input changed: {path}')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent/'data/amber14/tip3p.xml'
    if phase2.sha(xml) != fixture['force_field_xml_sha256']:
        raise ValueError('reference water XML changed')
    args.output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py', ROOT/'scripts/phase2_ensemble.py',
             ROOT/'scripts/phase2_internal_ensemble.py', ROOT/'scripts/phase2_matched_water_reference.py',
             ROOT/'scripts/phase2_momentum_convention.py', ROOT/'scripts/phase2_molecular_npt.py',
             ROOT/'scripts/phase2_nve.py', ROOT/'examples/phase2_ensemble.rs', ROOT/'Cargo.lock',
             PROTOCOL, GRID, phase2.PROFILE, xml, BINARY, FIXTURE/'manifest.json',
             FIXTURE/'tip3p.prmtop', FIXTURE/'tip3p.inpcrd', FIXTURE/'tip3p.pdb', PREFLIGHT, PRIOR]
    if args.mode == 'investigation':
        files.append(pilot_manifest)
    for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
        files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    pins = phase2.snapshot_sources(list(dict.fromkeys(files)), args.output)
    commit = subprocess.check_output(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'], text=True).strip()
    report = {'schema_version': 1, 'status': 'running', 'mode': args.mode, 'scope': protocol['scope'],
              'input_sha256': pins, 'source_commit': commit, 'reference_versions': versions, 'cases': []}
    phase2.write_json(args.output/'launch.json', report)
    active = {}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENMM_CPU_THREADS='1', OPENBLAS_NUM_THREADS='1')
    def interrupted(signum, _frame):
        raise InterruptedError(f'controller received signal {signum}')
    signal.signal(signal.SIGTERM, interrupted)
    signal.signal(signal.SIGINT, interrupted)
    try:
        for dt in protocol['timestep_fs']:
            pending = list(range(1, len(plan['seed_triplets'])+1))
            while pending or active:
                while pending and len(active) < plan['parallel_workers']:
                    replica = pending.pop(0)
                    directory = args.output/f'{dt}fs-{replica}'
                    directory.mkdir()
                    command = [sys.executable, str(Path(__file__).resolve()), '--worker', '--mode', args.mode,
                               '--dt', str(dt), '--replica', str(replica), '--output', str(args.output)]
                    stdout, stderr = (directory/'worker.stdout').open('x'), (directory/'worker.stderr').open('x')
                    child = subprocess.Popen(command, stdout=stdout, stderr=stderr, env=env, start_new_session=True)
                    active[child.pid] = {'child': child, 'stdout': stdout, 'stderr': stderr,
                                         'directory': directory, 'started': time.monotonic(),
                                         'timestep_fs': dt, 'replica': replica}
                for pid, item in list(active.items()):
                    done, status, usage = os.wait4(pid, os.WNOHANG)
                    timed_out = False
                    if not done and time.monotonic()-item['started'] >= plan['case_wall_seconds']:
                        try:
                            os.killpg(pid, signal.SIGKILL)
                        except ProcessLookupError:
                            pass
                        done, status, usage = os.wait4(pid, 0)
                        timed_out = True
                    if not done:
                        continue
                    code = os.waitstatus_to_exitcode(status)
                    item['child'].returncode = code
                    item['stdout'].close()
                    item['stderr'].close()
                    path = item['directory']/'result.json'
                    case = phase2.load_json(path.read_text()) if path.exists() else {
                        'timestep_fs': item['timestep_fs'], 'replica': item['replica'], 'status': 'failed_or_incomplete'}
                    case.update(worker_exit_code=code, worker_timed_out=timed_out,
                                worker_elapsed_seconds=time.monotonic()-item['started'], peak_worker_rss_kib=usage.ru_maxrss)
                    report['cases'].append(case)
                    with (args.output/'events.jsonl').open('a') as stream:
                        stream.write(json.dumps({'timestep_fs': item['timestep_fs'], 'replica': item['replica'],
                                                 'status': case['status'], 'exit_code': code, 'timed_out': timed_out})+'\n')
                        stream.flush()
                        os.fsync(stream.fileno())
                    print(f"{item['timestep_fs']} fs replica {item['replica']}: {case['status']}", flush=True)
                    del active[pid]
                if active:
                    time.sleep(.2)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('pinned source or input changed')
        if not all(c['status'] == 'completed' and c['worker_exit_code'] == 0 and not c['worker_timed_out'] for c in report['cases']):
            report['status'] = 'failed_or_incomplete'
        elif args.mode == 'pilot':
            report['status'] = 'matched_water_pipeline_pilot_passed'
        else:
            report['ensemble_assessment'] = phase2_ensemble.compare_replicas(report['cases'])
            report['status'] = ('matched_water_engineering_screens_passed_qualification_open'
                                if all(x['status'] == 'engineering_screen_passed' for x in report['ensemble_assessment'].values())
                                else 'matched_water_ensemble_unresolved')
    except Exception as error:
        report.update(status='failed_or_incomplete', error=str(error))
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
    phase2.write_json(args.output/'manifest.json', report)
    print(f"{report['status']}: {args.output/'manifest.json'}", flush=True)
    return int(report['status'] == 'failed_or_incomplete')


if __name__ == '__main__':
    raise SystemExit(main())
