#!/usr/bin/env python3
"""Recover completed native water runs after interruption; restart references."""
import argparse
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time

import phase2
import phase2_ensemble
import phase2_internal_ensemble
import phase2_matched_water_ensemble as original

OLD = original.RECOVERY/'matched-water-ensemble-long-v1'
RUN = original.RECOVERY/'matched-water-ensemble-recovery-v3'
REPORT = original.GATE/'MATCHED_WATER_ENSEMBLE_RECOVERY_V3_20261114.md'
NATIVE_FILES = ('settings.json', 'constraints.jsonl', 'samples.jsonl', 'momentum.jsonl',
                'capture.json', 'native-process.json', 'native.stdout', 'native.stderr')


def verify_pins(pins):
    for path, digest in pins.items():
        if not Path(path).is_file() or phase2.sha(path) != digest:
            raise ValueError(f'pinned input differs: {path}')


def recover_native(directory, settings, _timeout, replica):
    source = OLD/f'1fs-{replica}'/'pressure'
    if phase2.load_json((source/'settings.json').read_text()) != settings:
        raise ValueError('saved native settings differ from frozen protocol')
    process = phase2.load_json((source/'native-process.json').read_text())
    if process.get('exit_code') != 0 or not isinstance(process.get('wall_seconds'), (int, float)):
        raise ValueError('saved native process did not complete successfully')
    directory.mkdir()
    for name in NATIVE_FILES:
        shutil.copyfile(source/name, directory/name)
        if phase2.sha(source/name) != phase2.sha(directory/name):
            raise ValueError(f'copied native output differs: {name}')
    total = settings['warmup_steps']+settings['sample_steps']
    geometry = phase2.verify_history(directory/'constraints.jsonl', total)
    capture = phase2.load_json((directory/'capture.json').read_text())
    expected = [total*i//5 for i in range(1, 6)]
    if (geometry['constraint_count'] != 342 or capture['completed_steps'] != total
            or capture['degrees_of_freedom'] != 681
            or capture.get('momentum_projection') != 'mass-weighted-after-each-step'
            or [x['step'] for x in capture['checkpoints']] != expected
            or capture['trial_count'] != total//25):
        raise ValueError('saved native capture, constraints or pressure schedule differs')
    samples = [phase2.load_json(line) for line in (directory/'samples.jsonl').read_text().splitlines()]
    momentum = [phase2.load_json(line) for line in (directory/'momentum.jsonl').read_text().splitlines()]
    interval, warmup = settings['sample_interval'], settings['warmup_steps']
    if ([r['step'] for r in samples] != list(range(warmup+interval, total+1, interval))
            or [r['step'] for r in momentum] != list(range(0, total+1, interval))):
        raise ValueError('saved native sample schedule differs')
    fraction = phase2_internal_ensemble.maximum_com_fraction(momentum, 'total_kinetic_kj_mol')
    return {'capture': capture, 'geometry': geometry, 'samples': samples, 'momentum': momentum,
            'max_com_fraction': fraction, 'elapsed_seconds': process['wall_seconds']}


def worker(dt, replica):
    protocol = phase2.load_json(original.PROTOCOL.read_text())
    _, grid = original.prerequisites(protocol)
    if dt == 1:
        original.run_native = lambda directory, settings, timeout: recover_native(directory, settings, timeout, replica)
    args = argparse.Namespace(mode='investigation', dt=dt, replica=replica, output=RUN)
    return original.worker(args, protocol, grid)


def controller():
    old_launch = phase2.load_json((OLD/'launch.json').read_text())
    if old_launch.get('status') != 'running' or old_launch.get('mode') != 'investigation':
        raise ValueError('unexpected interrupted launch record')
    if (OLD/'manifest.json').exists():
        raise ValueError('original investigation has a final manifest; assess it first')
    pins = dict(old_launch['input_sha256'])
    pins[str(Path(__file__).resolve())] = phase2.sha(Path(__file__).resolve())
    for replica in (1, 2, 3):
        for name in NATIVE_FILES:
            path = OLD/f'1fs-{replica}'/'pressure'/name
            pins[str(path)] = phase2.sha(path)
    verify_pins(pins)
    protocol = phase2.load_json(original.PROTOCOL.read_text())
    original.prerequisites(protocol)
    RUN.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'running', 'mode': 'investigation',
              'scope': old_launch['scope'], 'input_sha256': pins,
              'source_commit': old_launch['source_commit'], 'reference_versions': old_launch['reference_versions'],
              'recovery': {'original_run': str(OLD), 'original_launch_sha256': phase2.sha(OLD/'launch.json'),
                           'method': 'copy and verify completed 1 fs native outputs; restart reference runs from original seeds',
                           'original_partial_reference_retained': True}, 'cases': []}
    phase2.write_json(RUN/'launch.json', report)
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENMM_CPU_THREADS='1', OPENBLAS_NUM_THREADS='1')
    active = {}
    def interrupted(signum, _frame):
        raise InterruptedError(f'controller received signal {signum}')
    signal.signal(signal.SIGTERM, interrupted)
    signal.signal(signal.SIGINT, interrupted)
    try:
        for dt in (1, 2):
            for replica in (1, 2, 3):
                directory = RUN/f'{dt}fs-{replica}'
                directory.mkdir()
                stdout, stderr = (directory/'worker.stdout').open('x'), (directory/'worker.stderr').open('x')
                proc = subprocess.Popen([sys.executable, str(Path(__file__).resolve()), '--worker',
                                         '--dt', str(dt), '--replica', str(replica)],
                                        stdout=stdout, stderr=stderr, env=env, start_new_session=True)
                active[proc.pid] = (proc, stdout, stderr, directory, time.monotonic(), replica)
            while active:
                for pid, item in list(active.items()):
                    proc, stdout, stderr, directory, started, replica = item
                    done, status, usage = os.wait4(pid, os.WNOHANG)
                    timed_out = False
                    if not done and time.monotonic()-started >= protocol['investigation']['case_wall_seconds']:
                        os.killpg(pid, signal.SIGKILL)
                        done, status, usage = os.wait4(pid, 0)
                        timed_out = True
                    if not done:
                        continue
                    code = os.waitstatus_to_exitcode(status)
                    proc.returncode = code
                    stdout.close()
                    stderr.close()
                    path = directory/'result.json'
                    case = phase2.load_json(path.read_text()) if path.exists() else {
                        'timestep_fs': dt, 'replica': replica, 'status': 'failed_or_incomplete'}
                    case.update(worker_exit_code=code, worker_timed_out=timed_out,
                                worker_elapsed_seconds=time.monotonic()-started, peak_worker_rss_kib=usage.ru_maxrss)
                    report['cases'].append(case)
                    with (RUN/'events.jsonl').open('a') as stream:
                        stream.write(json.dumps({'timestep_fs': dt, 'replica': replica, 'status': case['status'],
                                                 'exit_code': code, 'timed_out': timed_out})+'\n')
                        stream.flush()
                        os.fsync(stream.fileno())
                    print(f"{dt} fs replica {replica}: {case['status']}", flush=True)
                    del active[pid]
                if active:
                    time.sleep(.2)
        verify_pins(pins)
        if not all(c['status'] == 'completed' and c['worker_exit_code'] == 0 and not c['worker_timed_out']
                   for c in report['cases']):
            report['status'] = 'failed_or_incomplete'
        else:
            report['ensemble_assessment'] = phase2_ensemble.compare_replicas(report['cases'])
            report['status'] = ('matched_water_engineering_screens_passed_qualification_open'
                                if all(x['status'] == 'engineering_screen_passed'
                                       for x in report['ensemble_assessment'].values())
                                else 'matched_water_ensemble_unresolved')
    except Exception as error:
        report.update(status='failed_or_incomplete', error=str(error))
    finally:
        for pid, (proc, stdout, stderr, _directory, _started, _replica) in active.items():
            try:
                os.killpg(pid, signal.SIGKILL)
                os.wait4(pid, 0)
            except (ProcessLookupError, ChildProcessError):
                pass
            stdout.close()
            stderr.close()
    phase2.write_json(RUN/'manifest.json', report)
    print(f"{report['status']}: {RUN/'manifest.json'}", flush=True)
    return int(report['status'] == 'failed_or_incomplete')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker', action='store_true')
    parser.add_argument('--dt', type=int, choices=(1, 2))
    parser.add_argument('--replica', type=int, choices=(1, 2, 3))
    args = parser.parse_args()
    if args.worker:
        if args.dt is None or args.replica is None:
            parser.error('worker requires dt and replica')
        return worker(args.dt, args.replica)
    if args.dt is not None or args.replica is not None:
        parser.error('dt and replica require worker')
    return controller()


if __name__ == '__main__':
    raise SystemExit(main())
