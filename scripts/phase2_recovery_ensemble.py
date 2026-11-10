#!/usr/bin/env python3
"""Run a versioned recovery water investigation with bounded worker processes."""
import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

import phase2
import phase2_ensemble
import phase2_internal_ensemble

ROOT = phase2.ROOT
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
GRID = GATE / 'ensemble-reference-resource-followup-v4.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('binary', 'fixture', 'preflight', 'pilot', 'protocol', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--controller-pilot', type=Path)
    parser.add_argument('--worker', action='store_true')
    parser.add_argument('--dt', type=int, choices=[1, 2])
    parser.add_argument('--replica', type=int, choices=[1, 2, 3])
    args = parser.parse_args()
    for name in ('binary', 'fixture', 'preflight', 'pilot', 'protocol', 'output'):
        setattr(args, name, getattr(args, name).resolve())
    if args.controller_pilot is not None:
        args.controller_pilot = args.controller_pilot.resolve()
    protocol = phase2.load_json(args.protocol.read_text())
    cases = protocol['cases']
    if (protocol['schema_version'] != 1 or protocol['mode'] not in ('pilot', 'investigation') or
            not cases['timestep_fs'] or any(dt not in (1, 2) for dt in cases['timestep_fs']) or
            not 1 <= len(cases['seed_triplets']) <= 3 or
            not 1 <= protocol['parallel_workers'] <= 3 or protocol['case_wall_seconds'] <= 0):
        raise ValueError('unsupported recovery protocol')
    for path, key, status in ((args.fixture / 'manifest.json', 'fixture_manifest_sha256', 'prepared-engineering-fixture'),
                              (args.preflight / 'manifest.json', 'pme_preflight_manifest_sha256', 'retained_recovery_state_cpu96_comparison_passed'),
                              (args.pilot / 'manifest.json', 'internal_pilot_manifest_sha256', 'bounded_recovery_pipeline_pilot_passed')):
        if phase2.sha(path) != protocol[key] or phase2.load_json(path.read_text())['status'] != status:
            raise ValueError(f'prerequisite differs or did not pass: {path}')
    if protocol['mode'] == 'investigation':
        if args.controller_pilot is None:
            raise ValueError('investigation requires a completed controller pilot')
        controller_manifest = args.controller_pilot / 'manifest.json'
        controller_result = phase2.load_json(controller_manifest.read_text())
        if (phase2.sha(controller_manifest) != protocol['controller_pilot_manifest_sha256'] or
                controller_result['status'] != 'bounded_controller_pilot_passed' or
                controller_result['source_sha256'].get(str(Path(__file__).resolve())) != phase2.sha(__file__)):
            raise ValueError('controller pilot differs or did not pass')
    fixture = phase2.load_json((args.fixture / 'manifest.json').read_text())
    for name, digest in fixture['output_sha256'].items():
        if phase2.sha(args.fixture / name) != digest:
            raise ValueError(f'fixture changed: {name}')
    grid = phase2.load_json(GRID.read_text())
    if grid['reference_pme_grid'] != [96, 96, 96] or grid['reference_pme_alpha_per_nm'] != 6.393:
        raise ValueError('reference grid differs')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml'
    if phase2.sha(xml) != fixture['force_field_xml_sha256']:
        raise ValueError('reference XML changed')
    if protocol['mode'] == 'investigation':
        pilot_sources = controller_result['source_sha256']
        checked = [args.binary, GRID, phase2.PROFILE, xml, ROOT / 'examples/phase2_ensemble.rs',
                   ROOT / 'scripts/phase2_internal_ensemble.py', ROOT / 'scripts/phase2_momentum_convention.py',
                   ROOT / 'scripts/phase2_ensemble.py', ROOT / 'scripts/phase2.py',
                   ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py']
        if any(pilot_sources.get(str(path)) != phase2.sha(path) for path in checked):
            raise ValueError('controller pilot used different executable or source bytes')
    if args.worker:
        if args.dt not in cases['timestep_fs'] or not args.replica or args.replica > len(cases['seed_triplets']):
            raise ValueError('invalid worker case')
        return phase2_internal_ensemble.worker(args, protocol, grid)
    if args.dt is not None or args.replica is not None:
        raise ValueError('worker arguments are not valid for the controller')
    if protocol['mode'] == 'investigation' and (cases['timestep_fs'] != [1, 2] or len(cases['seed_triplets']) != 3):
        raise ValueError('investigation requires three replicas at both timesteps')
    args.output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2_internal_ensemble.py',
             ROOT / 'scripts/phase2_momentum_convention.py', ROOT / 'scripts/phase2_ensemble.py',
             ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             ROOT / 'examples/phase2_ensemble.rs', args.protocol, GRID, phase2.PROFILE, xml, args.binary,
             args.fixture / 'manifest.json', args.fixture / 'tip3p.prmtop', args.fixture / 'tip3p.inpcrd',
             args.fixture / 'tip3p.pdb', args.preflight / 'manifest.json', args.pilot / 'manifest.json']
    if args.controller_pilot is not None:
        files.append(args.controller_pilot / 'manifest.json')
    pins = phase2.snapshot_sources(files, args.output)
    git = lambda *parts: subprocess.check_output(['git', '-C', str(ROOT), *parts])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    (args.output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'running', 'source_sha256': pins, 'source_commit': commit,
              'tracked_diff_sha256': phase2.sha(args.output / 'tracked.patch'), 'reference_versions': versions,
              'scope': protocol['scope'], 'cases': []}
    phase2.write_json(args.output / 'launch.json', report)
    env = {**os.environ, 'RAYON_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'OPENMM_CPU_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
    active = {}

    def interrupted(signum, _frame):
        raise InterruptedError(f'controller received signal {signum}')
    signal.signal(signal.SIGTERM, interrupted)
    signal.signal(signal.SIGINT, interrupted)
    try:
        for dt in cases['timestep_fs']:
            pending = list(range(1, len(cases['seed_triplets']) + 1))
            while pending or active:
                while pending and len(active) < protocol['parallel_workers']:
                    replica = pending.pop(0)
                    directory = args.output / f'{dt}fs-{replica}'
                    directory.mkdir()
                    command = [sys.executable, str(Path(__file__).resolve()), '--worker', '--dt', str(dt), '--replica', str(replica)]
                    for name in ('binary', 'fixture', 'preflight', 'pilot', 'protocol', 'output'):
                        command.extend(['--' + name, str(getattr(args, name))])
                    if args.controller_pilot is not None:
                        command.extend(['--controller-pilot', str(args.controller_pilot)])
                    stdout, stderr = (directory / 'worker.stdout').open('x'), (directory / 'worker.stderr').open('x')
                    child = subprocess.Popen(command, stdout=stdout, stderr=stderr, env=env, start_new_session=True)
                    active[child.pid] = {'child': child, 'stdout': stdout, 'stderr': stderr, 'directory': directory,
                                         'started': time.monotonic(), 'timestep_fs': dt, 'replica': replica}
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
                    exit_code = os.waitstatus_to_exitcode(status)
                    item['child'].returncode = exit_code
                    item['stdout'].close()
                    item['stderr'].close()
                    result_path = item['directory'] / 'result.json'
                    case = phase2.load_json(result_path.read_text()) if result_path.exists() else {
                        'timestep_fs': item['timestep_fs'], 'replica': item['replica'], 'status': 'failed_or_incomplete'}
                    case.update(worker_exit_code=exit_code, worker_timed_out=timed_out,
                                worker_elapsed_seconds=time.monotonic() - item['started'], peak_worker_rss_kib=usage.ru_maxrss)
                    report['cases'].append(case)
                    with (args.output / 'events.jsonl').open('a') as stream:
                        stream.write(json.dumps({'timestep_fs': item['timestep_fs'], 'replica': item['replica'],
                                                 'status': case['status'], 'exit_code': exit_code, 'timed_out': timed_out}, allow_nan=False) + '\n')
                        stream.flush()
                        os.fsync(stream.fileno())
                    print(f"{item['timestep_fs']} fs replica {item['replica']}: {case['status']}", flush=True)
                    del active[pid]
                if active:
                    time.sleep(.2)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('pinned source or input changed during investigation')
        report['ending_commit'] = git('rev-parse', 'HEAD').decode().strip()
        if not all(c['status'] == 'completed' and c['worker_exit_code'] == 0 and not c['worker_timed_out'] for c in report['cases']):
            report['status'] = 'failed_or_incomplete'
        elif protocol['mode'] == 'pilot':
            report['status'] = 'bounded_controller_pilot_passed'
        else:
            report['ensemble_assessment'] = phase2_ensemble.compare_replicas(report['cases'])
            report['status'] = ('engineering_screens_passed_qualification_open'
                                if all(x['status'] == 'engineering_screen_passed' for x in report['ensemble_assessment'].values())
                                else 'completed_engineering_investigation_ensemble_unresolved')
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
    phase2.write_json(args.output / 'manifest.json', report)
    print(f"{report['status']}: {args.output / 'manifest.json'}")
    return 0 if report['status'] != 'failed_or_incomplete' else 1


if __name__ == '__main__':
    raise SystemExit(main())
