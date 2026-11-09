#!/usr/bin/env python3
"""Check each finer-PME TIP3P step from an independent matched state."""
import argparse
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
from openmm import unit

import validate_popc_source_gromacs as base
import validate_tip3p_finer_trajectory as ref

ROOT, GATE = ref.ROOT, ref.GATE
PROTOCOL = GATE/'TIP3P_LOCAL_STEP_PROTOCOL.md'
OUT = ROOT/'dev_archive/generated/tip3p-local-step-reference-20261109'


def worker(dt):
    data = json.loads((ref.TRAJECTORIES/f'{dt}fs.json').read_text())
    if data['completed_steps'] != 500 or len(data['frames']) != 500:
        raise ValueError('incomplete trajectory')
    initial = data['frames'][0]
    box = ref.vector(initial['box_nm'], (3,))
    q = ref.whole_waters(ref.vector(initial['positions_nm'], (ref.N, 3)), box)
    v = ref.vector(initial['velocities_nm_ps'], (ref.N, 3))
    system, integ, ctx, masses, charges, sigmas, eps, pi, pj = ref.prepare_reference(q, v, box, dt)
    maximum = {'position_nm': 0., 'velocity_nm_ps': 0., 'box_nm': 0., 'temperature_k': 0.,
               'constraint_relative_error': 0., 'pressure_bar': 0., 'force_kj_mol_nm': 0.}
    first, crossings, max_scale, max_thermo = {}, 0, 0., 0.
    for step, frame in enumerate(data['frames']):
        if frame['step'] != step:
            raise ValueError('frame order differs')
        next_state = data['frames'][step+1] if step < 499 else data['final_state']
        box = ref.vector(frame['box_nm'], (3,)).copy()
        q = ref.whole_waters(ref.vector(frame['positions_nm'], (ref.N, 3)), box)
        v = ref.vector(frame['velocities_nm_ps'], (ref.N, 3)).copy()
        ref.set_box(ctx, box)
        ctx.setPositions(q*unit.nanometer)
        ctx.setVelocities(v*unit.nanometer/unit.picosecond)
        force = ref.vector(ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole/unit.nanometer), (ref.N, 3))
        pressure, counts = ref.pressure(ctx, q, v, box, masses, charges, sigmas, eps, pi, pj)
        crossings += sum(counts)
        gf = ref.vector(frame['forces_kj_mol_nm'], (ref.N, 3))
        gp = ref.vector(frame['pressure_bar'], (3,))
        fd, pd = np.abs(gf-force), np.abs(gp-pressure)
        maximum['force_kj_mol_nm'] = max(maximum['force_kj_mol_nm'], float(np.max(fd)))
        maximum['pressure_bar'] = max(maximum['pressure_bar'], float(np.max(pd)))
        if np.any(fd > .01+1e-4*np.abs(force)) and 'force' not in first:
            first['force'] = step
        if np.any(pd > .25+1e-4*np.abs(pressure)) and 'pressure' not in first:
            first['pressure'] = step
        temperature = float(np.sum(masses[:, None]*v*v)/((3*ref.N-342)*ref.KB))
        factor = float(np.clip(math.sqrt(1.+(303.15/temperature-1.)*dt/1000.), .8, 1.25))
        max_thermo = max(max_thermo, abs(factor-1.))
        ctx.setVelocities((v*factor)*unit.nanometer/unit.picosecond)
        integ.setCurrentIntegrator(0)
        integ.step(1)
        projected = ref.vector(ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer), (ref.N, 3))
        whole = ref.whole_waters(projected, box)
        center = np.repeat(np.mean(whole.reshape((ref.NW, 3, 3)), axis=1), 3, axis=0)
        baro = 4.5e-5*dt/(3*2000.)
        lateral = 1-baro*(1-.5*(pressure[0]+pressure[1]))
        normal = 1-baro*(1-pressure[2])
        scale = np.array([lateral, lateral, normal])
        if not np.isfinite(scale).all() or np.min(scale) <= 0:
            raise ValueError('invalid pressure scale')
        max_scale = max(max_scale, float(np.max(np.abs(scale-1))))
        qnext, nextbox = whole+(scale-1)*center, box*scale
        ref.set_box(ctx, nextbox)
        ctx.setPositions(qnext*unit.nanometer)
        integ.setCurrentIntegrator(1)
        integ.step(1)
        vnext = ref.vector(ctx.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(
            unit.nanometer/unit.picosecond), (ref.N, 3))
        actual_q = ref.vector(next_state['positions_nm'], (ref.N, 3))
        actual_v = ref.vector(next_state['velocities_nm_ps'], (ref.N, 3))
        actual_box = ref.vector(next_state['box_nm'], (3,))
        delta = actual_q-qnext
        delta -= nextbox*np.rint(delta/nextbox)
        reference_temp = float(np.sum(masses[:, None]*vnext*vnext)/((3*ref.N-342)*ref.KB))
        errors = {'position_nm': float(np.max(np.abs(delta))),
                  'velocity_nm_ps': float(np.max(np.abs(actual_v-vnext))),
                  'box_nm': float(np.max(np.abs(actual_box-nextbox))),
                  'temperature_k': abs(float(next_state['temperature_k'])-reference_temp),
                  'constraint_relative_error': max(ref.constraint_error(actual_q, actual_box, system),
                                                   ref.constraint_error(qnext, nextbox, system))}
        limits = {'position_nm': 1e-7, 'velocity_nm_ps': 1e-5, 'box_nm': 1e-8,
                  'temperature_k': .001, 'constraint_relative_error': 1e-4}
        for key, value in errors.items():
            if not math.isfinite(value):
                raise ValueError(f'nonfinite {key}')
            maximum[key] = max(maximum[key], value)
            if value > limits[key] and key not in first:
                first[key] = step
    sensitivity = {'cutoff_crossings': crossings, 'max_scale_change': max_scale,
                   'max_thermostat_change': max_thermo}
    passed = not first and max_scale > 1e-10 and max_thermo > 1e-8
    print(json.dumps({'passed': bool(passed), 'transitions_checked': 500, 'maximum': maximum,
                      'first_failed_step': first, 'sensitivity': sensitivity}, allow_nan=False))


def main(dt):
    OUT.mkdir(parents=True, exist_ok=True)
    report_path = GATE/f'tip3p-local-step-{dt}fs.json'
    stdout_path, stderr_path = OUT/f'{dt}fs.stdout', OUT/f'{dt}fs.stderr'
    if report_path.exists() or stdout_path.exists() or stderr_path.exists():
        raise FileExistsError('refusing to overwrite local-step comparison')
    capture = json.loads(ref.CAPTURE.read_text())
    failed = GATE/f'tip3p-finer-independent-reference-{dt}fs.json'
    if capture['status'] != 'passed' or json.loads(failed.read_text())['status'] != 'failed':
        raise ValueError('missing finer capture or failed replay')
    traj = ref.TRAJECTORIES/f'{dt}fs.json'
    if base.sha(traj) != next(c for c in capture['cases'] if c['timestep_fs'] == dt)['stdout_sha256']:
        raise ValueError('trajectory changed')
    paths = [Path(__file__).resolve(), Path(ref.__file__).resolve(), PROTOCOL, failed, ref.CAPTURE,
             ref.FIXTURE_REPORT, ref.XML, ref.FIXTURE/'tip3p.pdb', traj]
    pins = {str(p): base.sha(p) for p in paths}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins, 'timestep_fs': dt}
    try:
        def limit():
            resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', RAYON_NUM_THREADS='1')
        command = [sys.executable, str(Path(__file__).resolve()), '--worker', str(dt)]
        start = time.monotonic()
        with stdout_path.open('xb') as stdout, stderr_path.open('xb') as stderr:
            process = subprocess.Popen(command, cwd=ROOT, env=env, stdout=stdout, stderr=stderr,
                                       stdin=subprocess.DEVNULL, preexec_fn=limit)
            timed_out = False
            while True:
                pid, status, usage = os.wait4(process.pid, os.WNOHANG)
                if pid:
                    break
                if time.monotonic()-start >= 300:
                    timed_out = True
                    process.kill()
                    _, status, usage = os.wait4(process.pid, 0)
                    break
                time.sleep(.05)
        report['run'] = {'command': command, 'exit_code': os.waitstatus_to_exitcode(status),
                         'timed_out': timed_out, 'wall_seconds': time.monotonic()-start,
                         'peak_rss_kib': usage.ru_maxrss, 'stdout_sha256': base.sha(stdout_path),
                         'stderr_sha256': base.sha(stderr_path)}
        if report['run']['exit_code'] != 0 or timed_out:
            raise ValueError(f'local-step worker failed: {stderr_path.read_text(errors="replace")[-2000:]}')
        report['result'] = json.loads(stdout_path.read_text())
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during local-step comparison')
        if report['result']['passed']:
            report['status'] = 'passed'
        else:
            report['failure'] = 'local-step comparison or sensitivity limit failed'
    except Exception as error:
        report['failure'] = str(error)
    report_path.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'timestep_fs', 'run', 'result')}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--worker', type=int, choices=(1, 2))
    parser.add_argument('--case', type=int, choices=(1, 2))
    args = parser.parse_args()
    if args.worker is not None:
        worker(args.worker)
    elif args.case is not None:
        main(args.case)
    else:
        parser.error('select --case or --worker')
