#!/usr/bin/env python3
"""Trace the first finer-PME force failure in each independent TIP3P replay."""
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
PROTOCOL = GATE/'TIP3P_FIRST_FAILURE_TRACE_PROTOCOL.md'
OUT = ROOT/'dev_archive/generated/tip3p-first-failure-trace-20261109'


def distances(q, box, pi, pj):
    delta = q[pi]-q[pj]
    delta -= box*np.rint(delta/box)
    return np.linalg.norm(delta, axis=1)


def worker(dt):
    data = json.loads((ref.TRAJECTORIES/f'{dt}fs.json').read_text())
    prior = json.loads((GATE/f'tip3p-finer-independent-reference-{dt}fs.json').read_text())
    target = prior['result']['first_failed_step']['force']
    initial = data['frames'][0]
    box = ref.vector(initial['box_nm'], (3,)).copy()
    q = ref.whole_waters(ref.vector(initial['positions_nm'], (ref.N, 3)), box)
    v = ref.vector(initial['velocities_nm_ps'], (ref.N, 3)).copy()
    system, integ, ctx, masses, charges, sigmas, eps, pi, pj = ref.prepare_reference(q, v, box, dt)
    for step, frame in enumerate(data['frames']):
        if frame['step'] != step:
            raise ValueError('frame order differs')
        gf = ref.vector(frame['forces_kj_mol_nm'], (ref.N, 3))
        force = ref.vector(ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole/unit.nanometer), (ref.N, 3))
        difference = np.abs(gf-force)
        mask = difference > .01+1e-4*np.abs(force)
        if np.any(mask):
            if step != target:
                raise ValueError(f'first failure moved: {step}, expected {target}')
            gbox = ref.vector(frame['box_nm'], (3,))
            gq = ref.whole_waters(ref.vector(frame['positions_nm'], (ref.N, 3)), gbox)
            d_ref, d_gumol = distances(q, box, pi, pj), distances(gq, gbox, pi, pj)
            different = np.flatnonzero((d_ref < ref.RCUT) != (d_gumol < ref.RCUT))
            failed_indices = np.argwhere(mask)
            failed_atoms = set(int(i) for i in failed_indices[:, 0])
            nearest = np.flatnonzero(np.isin(pi, list(failed_atoms)) | np.isin(pj, list(failed_atoms)))
            nearest = sorted(nearest, key=lambda k: min(abs(d_ref[k]-ref.RCUT), abs(d_gumol[k]-ref.RCUT)))[:20]
            def describe(index):
                return {'atoms': [int(pi[index]), int(pj[index])], 'reference_nm': float(d_ref[index]),
                        'gumol_nm': float(d_gumol[index]),
                        'membership_differs': bool((d_ref[index] < ref.RCUT) != (d_gumol[index] < ref.RCUT))}
            ref.set_box(ctx, gbox)
            ctx.setPositions(gq*unit.nanometer)
            same_force = ref.vector(ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
                unit.kilojoule_per_mole/unit.nanometer), (ref.N, 3))
            same_error = np.abs(gf-same_force)
            delta_q = gq-q
            delta_q -= box*np.rint(delta_q/box)
            result = {'reproduced_step': step, 'expected_step': target,
                      'force_components_over_limit': int(np.sum(mask)),
                      'failed_indices': [[int(a), int(b)] for a, b in failed_indices[:50]],
                      'maximum_force_error_kj_mol_nm': float(np.max(difference)),
                      'maximum_periodic_position_difference_nm': float(np.max(np.abs(delta_q))),
                      'cutoff_membership_mismatch_count': len(different),
                      'cutoff_membership_mismatches': [describe(i) for i in different[:50]],
                      'nearest_pairs_for_failed_atoms': [describe(i) for i in nearest],
                      'same_state_max_force_error_kj_mol_nm': float(np.max(same_error)),
                      'same_state_force_components_over_limit': int(np.sum(same_error > .01+1e-4*np.abs(same_force)))}
            print(json.dumps(result, allow_nan=False))
            return
        if step >= target:
            raise ValueError('previously recorded force failure was not reproduced')
        pressure, _ = ref.pressure(ctx, q, v, box, masses, charges, sigmas, eps, pi, pj)
        temperature = float(np.sum(masses[:, None]*v*v)/((3*ref.N-342)*ref.KB))
        factor = float(np.clip(math.sqrt(1.+(303.15/temperature-1.)*dt/1000.), .8, 1.25))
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
        q, box = whole+(scale-1)*center, box*scale
        ref.set_box(ctx, box)
        ctx.setPositions(q*unit.nanometer)
        integ.setCurrentIntegrator(1)
        integ.step(1)
        v = ref.vector(ctx.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(
            unit.nanometer/unit.picosecond), (ref.N, 3))
    raise ValueError('trajectory ended before recorded failure')


def main(dt):
    OUT.mkdir(parents=True, exist_ok=True)
    report_path = GATE/f'tip3p-first-failure-trace-{dt}fs.json'
    stdout_path, stderr_path = OUT/f'{dt}fs.stdout', OUT/f'{dt}fs.stderr'
    if report_path.exists() or stdout_path.exists() or stderr_path.exists():
        raise FileExistsError('refusing to overwrite failure trace')
    prior = GATE/f'tip3p-finer-independent-reference-{dt}fs.json'
    trajectory = ref.TRAJECTORIES/f'{dt}fs.json'
    capture = json.loads(ref.CAPTURE.read_text())
    if (json.loads(prior.read_text())['status'] != 'failed' or capture['status'] != 'passed' or
            base.sha(trajectory) != next(c for c in capture['cases'] if c['timestep_fs'] == dt)['stdout_sha256']):
        raise ValueError('failed replay or trajectory pin does not match')
    paths = [Path(__file__).resolve(), Path(ref.__file__).resolve(), PROTOCOL, prior, ref.CAPTURE,
             ref.FIXTURE_REPORT, ref.XML, ref.FIXTURE/'tip3p.pdb', trajectory]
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
            raise ValueError(f'failure trace worker failed: {stderr_path.read_text(errors="replace")[-2000:]}')
        report['result'] = json.loads(stdout_path.read_text())
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during failure trace')
        report['status'] = 'completed'
    except Exception as error:
        report['failure'] = str(error)
    report_path.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'timestep_fs', 'run', 'result')}))
    if report['status'] != 'completed':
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
