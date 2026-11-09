#!/usr/bin/env python3
"""Independently replay constrained TIP3P pressure/thermostat trajectories."""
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
import openmm as mm
from openmm import app, unit

import validate_ewald_lj_baseline_correction as correction
import validate_popc_source_gromacs as base

ROOT = base.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-engine'
FIXTURE = ROOT/'dev_archive/generated/tip3p-minimized-fixture-20261109'
TRAJECTORIES = ROOT/'dev_archive/generated/tip3p-minimized-trajectories-20261109'
CAPTURE = GATE/'tip3p-minimized-trajectories.json'
FIXTURE_REPORT = GATE/'tip3p-minimized-fixture.json'
PROTOCOL = GATE/'TIP3P_TRAJECTORY_PROTOCOL.md'
FOLLOWUP = GATE/'TIP3P_MINIMIZED_TRAJECTORY_FOLLOWUP.md'
OUT = ROOT/'dev_archive/generated/tip3p-minimized-independent-reference-20261109'
XML = Path(app.__file__).resolve().parent/'data/amber14/tip3p.xml'
BAR, KB, RCUT, STRAIN, ACCURACY = 16.60538783, .00831446284161522, .7, 1e-5, 1e-10
N, NW, STEPS = 342, 114, 500


def vector(value, shape):
    array = np.asarray(value, dtype=float)
    if array.shape != shape or not np.isfinite(array).all():
        raise ValueError(f'expected finite data with shape {shape}')
    return array


def set_box(context, box):
    context.setPeriodicBoxVectors(mm.Vec3(box[0], 0., 0.)*unit.nanometer,
                                  mm.Vec3(0., box[1], 0.)*unit.nanometer,
                                  mm.Vec3(0., 0., box[2])*unit.nanometer)


def whole_waters(positions, box):
    water = vector(positions, (N, 3)).reshape((NW, 3, 3)).copy()
    for site in (1, 2):
        delta = water[:, site, :]-water[:, 0, :]
        delta -= box*np.rint(delta/box)
        if np.any(np.abs(np.abs(delta)-box/2) < 1e-9):
            raise ValueError('ambiguous water periodic image')
        water[:, site, :] = water[:, 0, :]+delta
    return water.reshape((N, 3))


def prepare_reference(q, v, box, dt):
    pdb = app.PDBFile(str(FIXTURE/'tip3p.pdb'))
    ff = app.ForceField('amber14/tip3p.xml')
    system = ff.createSystem(pdb.topology, nonbondedMethod=app.Ewald, nonbondedCutoff=RCUT*unit.nanometer,
                             ewaldErrorTolerance=ACCURACY, rigidWater=True, flexibleConstraints=True,
                             removeCMMotion=False)
    if system.getNumParticles() != N or system.getNumConstraints() != N:
        raise ValueError('reference atom or rigid-water constraint count differs')
    nb = next(force for force in system.getForces() if isinstance(force, mm.NonbondedForce))
    nb.setUseDispersionCorrection(False)
    nb.setUseSwitchingFunction(False)
    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(N)])
    params = [nb.getParticleParameters(i) for i in range(N)]
    charges = np.array([x[0].value_in_unit(unit.elementary_charge) for x in params])
    sigmas = np.array([x[1].value_in_unit(unit.nanometer) for x in params])
    epsilons = np.array([x[2].value_in_unit(unit.kilojoule_per_mole) for x in params])
    if not np.isfinite(masses).all() or np.min(masses) <= 0 or abs(float(np.sum(charges))) > 1e-5:
        raise ValueError('invalid reference masses or charge')
    exception_pairs = {tuple(sorted((int(nb.getExceptionParameters(i)[0]), int(nb.getExceptionParameters(i)[1]))))
                       for i in range(nb.getNumExceptions())}
    expected = {(3*w+a, 3*w+b) for w in range(NW) for a, b in ((0, 1), (0, 2), (1, 2))}
    if exception_pairs != expected:
        raise ValueError('reference water exclusions differ')
    h = dt/1000.
    drift = mm.CustomIntegrator(h*unit.picoseconds)
    drift.setConstraintTolerance(1e-12)
    drift.addPerDofVariable('trial', 0.)
    drift.addComputePerDof('v', 'v+0.5*dt*f/m')
    drift.addComputePerDof('x', 'x+dt*v')
    drift.addComputePerDof('trial', 'x')
    drift.addConstrainPositions()
    drift.addComputePerDof('v', 'v+(x-trial)/dt')
    finish = mm.CustomIntegrator(h*unit.picoseconds)
    finish.setConstraintTolerance(1e-12)
    finish.addComputePerDof('v', 'v+0.5*dt*f/m')
    finish.addConstrainVelocities()
    integrator = mm.CompoundIntegrator()
    integrator.addIntegrator(drift)
    integrator.addIntegrator(finish)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    set_box(context, box)
    context.setPositions(q*unit.nanometer)
    context.setVelocities(v*unit.nanometer/unit.picosecond)
    if {tuple(sorted(m)) for m in context.getMolecules()} != {tuple(range(3*w, 3*w+3)) for w in range(NW)}:
        raise ValueError('reference molecule partition differs')
    i, j = np.triu_indices(N, 1)
    ordinary = (i//3) != (j//3)
    return system, integrator, context, masses, charges, sigmas, epsilons, i[ordinary], j[ordinary]


def cutoff_adjustment(q, plus, minus, box, plus_box, minus_box, pair_i, pair_j, charges, sigmas, epsilons):
    def distances(xyz, lengths):
        delta = xyz[pair_i]-xyz[pair_j]
        delta -= lengths*np.rint(delta/lengths)
        return np.linalg.norm(delta, axis=1)
    baseline, rp, rm = distances(q, box), distances(plus, plus_box), distances(minus, minus_box)
    if np.any(np.abs(baseline-RCUT) <= 1e-12):
        raise ValueError('ambiguous baseline cutoff membership')
    active = (charges[pair_i]*charges[pair_j] != 0) | (epsilons[pair_i]*epsilons[pair_j] != 0)
    crossed = np.flatnonzero(active & (((baseline < RCUT) != (rp < RCUT)) | ((baseline < RCUT) != (rm < RCUT))))
    alpha = math.sqrt(-math.log(2*ACCURACY))/RCUT
    def energy(r, i, j):
        sigma = (sigmas[i]+sigmas[j])/2
        epsilon = math.sqrt(epsilons[i]*epsilons[j])
        s6 = (sigma/r)**6
        return 4*epsilon*(s6*s6-s6)+138.935456*charges[i]*charges[j]*math.erfc(alpha*r)/r
    adjustments = []
    for k in crossed:
        i, j = int(pair_i[k]), int(pair_j[k])
        adjustments.append(correction.correct_difference(0., 0., baseline[k] < RCUT, rp[k] < RCUT,
                                                          rm[k] < RCUT, energy(rp[k], i, j), energy(rm[k], i, j)))
    return math.fsum(adjustments), len(crossed)


def pressure(context, q, v, box, masses, charges, sigmas, epsilons, pair_i, pair_j):
    q = whole_waters(q, box)
    centers = np.repeat(np.mean(q.reshape((NW, 3, 3)), axis=1), 3, axis=0)
    momentum = np.sum((masses[:, None]*v).reshape((NW, 3, 3)), axis=1)
    group_masses = np.sum(masses.reshape((NW, 3)), axis=1)
    kinetic = np.sum(momentum**2/group_masses[:, None], axis=0)
    volume = float(np.prod(box))
    values, counts = [], []
    for axis in range(3):
        energies, volumes, endpoints = [], [], []
        for sign in (1., -1.):
            xyz, cell = q.copy(), box.copy()
            xyz[:, axis] += sign*STRAIN*centers[:, axis]
            cell[axis] *= 1+sign*STRAIN
            set_box(context, cell)
            context.setPositions(xyz*unit.nanometer)
            energy = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            if not math.isfinite(energy):
                raise ValueError('nonfinite strained reference energy')
            energies.append(energy)
            volumes.append(float(np.prod(cell)))
            endpoints.append((xyz, cell))
        adjust, count = cutoff_adjustment(q, endpoints[0][0], endpoints[1][0], box,
                                           endpoints[0][1], endpoints[1][1], pair_i, pair_j,
                                           charges, sigmas, epsilons)
        values.append((kinetic[axis]/volume-(energies[0]-energies[1]+adjust)/(volumes[0]-volumes[1]))*BAR)
        counts.append(count)
    set_box(context, box)
    context.setPositions(q*unit.nanometer)
    restored = context.getState(getPositions=True, getVelocities=True)
    rq = vector(restored.getPositions(asNumpy=True).value_in_unit(unit.nanometer), (N, 3))
    rv = vector(restored.getVelocities(asNumpy=True).value_in_unit(unit.nanometer/unit.picosecond), (N, 3))
    rb = np.asarray(restored.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer))
    if np.max(np.abs(rq-q)) > 1e-12 or np.max(np.abs(rv-v)) > 1e-12 or np.max(np.abs(rb-np.diag(box))) > 1e-12:
        raise ValueError('reference state did not restore after strain probes')
    return np.array(values), counts


def constraint_error(q, box, system):
    worst = 0.
    for k in range(system.getNumConstraints()):
        a, b, target = system.getConstraintParameters(k)
        delta = q[a]-q[b]
        delta -= box*np.rint(delta/box)
        worst = max(worst, abs(np.linalg.norm(delta)/target.value_in_unit(unit.nanometer)-1))
    return float(worst)


def worker(dt):
    data = json.loads((TRAJECTORIES/f'{dt}fs.json').read_text())
    if data['completed_steps'] != STEPS or len(data['frames']) != STEPS or data['timestep_fs'] != dt:
        raise ValueError('trajectory length or timestep differs')
    first = data['frames'][0]
    box = vector(first['box_nm'], (3,)).copy()
    q = whole_waters(vector(first['positions_nm'], (N, 3)), box)
    v = vector(first['velocities_nm_ps'], (N, 3)).copy()
    system, integrator, ctx, masses, charges, sigmas, epsilons, pi, pj = prepare_reference(q, v, box, dt)
    maxima = {'position_nm': 0., 'velocity_nm_ps': 0., 'box_nm': 0., 'temperature_k': 0.,
              'pressure_bar': 0., 'force_kj_mol_nm': 0., 'constraint_relative_error': 0.}
    first_failure = {}
    crossings, max_scale_change, max_thermostat_change = 0, 0., 0.
    checkpoints = []
    initial_q = q.copy()
    for step, frame in enumerate(data['frames']):
        if frame['step'] != step:
            raise ValueError('frame order differs')
        gq, gv = vector(frame['positions_nm'], (N, 3)), vector(frame['velocities_nm_ps'], (N, 3))
        gf, gb = vector(frame['forces_kj_mol_nm'], (N, 3)), vector(frame['box_nm'], (3,))
        gp = vector(frame['pressure_bar'], (3,))
        temp = float(np.sum(masses[:, None]*v*v)/((3*N-342)*KB))
        force = vector(ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole/unit.nanometer), (N, 3))
        ref_pressure, counts = pressure(ctx, q, v, box, masses, charges, sigmas, epsilons, pi, pj)
        crossings += sum(counts)
        delta = gq-q
        delta -= box*np.rint(delta/box)
        error = {'position_nm': float(np.max(np.abs(delta))), 'velocity_nm_ps': float(np.max(np.abs(gv-v))),
                 'box_nm': float(np.max(np.abs(gb-box))), 'temperature_k': abs(float(frame['temperature_k'])-temp),
                 'pressure_bar': float(np.max(np.abs(gp-ref_pressure))),
                 'force_kj_mol_nm': float(np.max(np.abs(gf-force))),
                 'constraint_relative_error': max(constraint_error(gq, gb, system), constraint_error(q, box, system))}
        limits = {'position_nm': 1e-4, 'velocity_nm_ps': .01, 'box_nm': 1e-6, 'temperature_k': .1,
                  'constraint_relative_error': 1e-4}
        for key, value in error.items():
            if not math.isfinite(value):
                raise ValueError(f'nonfinite {key}')
            maxima[key] = max(maxima[key], value)
        for key, limit in limits.items():
            if error[key] > limit and key not in first_failure:
                first_failure[key] = step
        if np.any(np.abs(gf-force) > .01+1e-4*np.abs(force)) and 'force' not in first_failure:
            first_failure['force'] = step
        if np.any(np.abs(gp-ref_pressure) > .25+1e-4*np.abs(ref_pressure)) and 'pressure' not in first_failure:
            first_failure['pressure'] = step
        factor = float(np.clip(math.sqrt(1.+(303.15/temp-1.)*dt/1000.), .8, 1.25))
        max_thermostat_change = max(max_thermostat_change, abs(factor-1.))
        if step % 100 == 0 or step == STEPS-1:
            checkpoints.append({'step': step, 'errors': error, 'temperature_k': temp,
                                'reference_pressure_bar': ref_pressure.tolist(), 'cutoff_crossings': counts})
        ctx.setVelocities((v*factor)*unit.nanometer/unit.picosecond)
        integrator.setCurrentIntegrator(0)
        integrator.step(1)
        projected = vector(ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer), (N, 3))
        whole = whole_waters(projected, box)
        centroid = np.repeat(np.mean(whole.reshape((NW, 3, 3)), axis=1), 3, axis=0)
        baro = 4.5e-5*dt/(3*2000.)
        scale = np.array([1-baro*(1-.5*(ref_pressure[0]+ref_pressure[1])),
                          1-baro*(1-.5*(ref_pressure[0]+ref_pressure[1])),
                          1-baro*(1-ref_pressure[2])])
        if not np.isfinite(scale).all() or np.min(scale) <= 0:
            raise ValueError('invalid pressure scale')
        max_scale_change = max(max_scale_change, float(np.max(np.abs(scale-1))))
        q = whole+(scale-1)*centroid
        box = box*scale
        set_box(ctx, box)
        ctx.setPositions(q*unit.nanometer)
        integrator.setCurrentIntegrator(1)
        integrator.step(1)
        v = vector(ctx.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(
            unit.nanometer/unit.picosecond), (N, 3))
    final = data['final_state']
    final_q = vector(final['positions_nm'], (N, 3))
    final_v = vector(final['velocities_nm_ps'], (N, 3))
    final_box = vector(final['box_nm'], (3,))
    final_delta = final_q-q
    final_delta -= box*np.rint(final_delta/box)
    final_temp = float(np.sum(masses[:, None]*v*v)/((3*N-342)*KB))
    final_errors = {'position_nm': float(np.max(np.abs(final_delta))),
                    'velocity_nm_ps': float(np.max(np.abs(final_v-v))),
                    'box_nm': float(np.max(np.abs(final_box-box))),
                    'temperature_k': abs(float(final['temperature_k'])-final_temp),
                    'constraint_relative_error': max(constraint_error(final_q, final_box, system),
                                                     constraint_error(q, box, system))}
    final_limits = {'position_nm': 1e-4, 'velocity_nm_ps': .01, 'box_nm': 1e-6,
                    'temperature_k': .1, 'constraint_relative_error': 1e-4}
    for key, value in final_errors.items():
        if not math.isfinite(value):
            raise ValueError(f'nonfinite final {key}')
        maxima[key] = max(maxima[key], value)
        if value > final_limits[key] and key not in first_failure:
            first_failure[key] = STEPS
    movement = q-initial_q
    movement -= box*np.rint(movement/box)
    sensitivity = {'max_displacement_nm': float(np.max(np.abs(movement))), 'max_scale_change': max_scale_change,
                   'max_thermostat_change': max_thermostat_change, 'cutoff_crossings': crossings}
    passed = bool(not first_failure and sensitivity['max_displacement_nm'] > 1e-4 and
                  max_scale_change > 1e-10 and max_thermostat_change > 1e-8)
    print(json.dumps({'passed': passed, 'steps_compared': STEPS, 'maximum': maxima,
                      'final_state_errors': final_errors,
                      'first_failed_step': first_failure, 'sensitivity': sensitivity,
                      'checkpoints': checkpoints}, allow_nan=False))


def main(dt):
    OUT.mkdir(parents=True, exist_ok=True)
    report_path = GATE/f'tip3p-minimized-independent-reference-{dt}fs.json'
    stdout_path, stderr_path = OUT/f'{dt}fs.stdout', OUT/f'{dt}fs.stderr'
    if report_path.exists() or stdout_path.exists() or stderr_path.exists():
        raise FileExistsError('refusing to overwrite reference attempt')
    capture, fixture = json.loads(CAPTURE.read_text()), json.loads(FIXTURE_REPORT.read_text())
    if capture['status'] != 'passed' or fixture['status'] != 'passed':
        raise ValueError('trajectory capture or fixture has not passed')
    traj = TRAJECTORIES/f'{dt}fs.json'
    expected = next(c for c in capture['cases'] if c['timestep_fs'] == dt)
    if base.sha(traj) != expected['stdout_sha256']:
        raise ValueError('captured trajectory differs from its pin')
    for p in (FIXTURE/'tip3p.pdb', FIXTURE/'tip3p.prmtop', FIXTURE/'tip3p.inpcrd'):
        if base.sha(p) != fixture['output_sha256'][str(p)]:
            raise ValueError('fixture changed')
    paths = [Path(__file__).resolve(), Path(correction.__file__).resolve(), PROTOCOL, FOLLOWUP,
             GATE/f'tip3p-independent-reference-{dt}fs.json',
             CAPTURE, FIXTURE_REPORT, XML, traj, FIXTURE/'tip3p.pdb', FIXTURE/'tip3p.prmtop']
    pins = {str(p): base.sha(p) for p in paths}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins,
              'timestep_fs': dt, 'openmm_version': mm.version.version}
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
                         'timed_out': timed_out, 'wall_seconds': time.monotonic()-start, 'peak_rss_kib': usage.ru_maxrss,
                         'stdout_sha256': base.sha(stdout_path), 'stderr_sha256': base.sha(stderr_path)}
        if report['run']['exit_code'] != 0 or timed_out:
            raise ValueError(f'reference worker failed: {stderr_path.read_text(errors="replace")[-2500:]}')
        report['result'] = json.loads(stdout_path.read_text())
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during reference replay')
        if report['result']['passed']:
            report['status'] = 'passed'
        else:
            report['failure'] = 'one or more prospective comparison or sensitivity limits failed'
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
