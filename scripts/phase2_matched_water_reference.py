#!/usr/bin/env python3
"""Independent water trajectory with explicit step-end COM projection."""
import json
import math
import os
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

import phase2_ensemble

R = .00831446261815324


def reference_run(fixture, dt, seeds, grid, total_steps, sample_interval,
                  checkpoint_steps, progress_path):
    if (dt not in (1, 2) or total_steps <= 0 or sample_interval <= 0
            or total_steps % sample_interval or any(s <= 0 or s > total_steps or s % sample_interval
                                                    for s in checkpoint_steps)):
        raise ValueError('invalid matched reference schedule')
    system = phase2_ensemble.reference_system(fixture, 'CPU', constrained=True, pme_settings=grid)
    barostat = mm.MonteCarloBarostat(1*unit.bar, 303.15*unit.kelvin, 25)
    barostat.setRandomNumberSeed(seeds[2])
    system.addForce(barostat)
    integrator = mm.LangevinMiddleIntegrator(303.15*unit.kelvin, 10/unit.picosecond,
                                             dt*.001*unit.picoseconds)
    integrator.setConstraintTolerance(1e-9)
    integrator.setRandomNumberSeed(seeds[1])
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('CPU'), {'Threads': '1'})
    restart = app.AmberInpcrdFile(str(Path(fixture)/'tip3p.inpcrd'))
    context.setPeriodicBoxVectors(*restart.boxVectors)
    context.setPositions(restart.positions)
    context.applyConstraints(1e-9)
    context.setVelocitiesToTemperature(303.15*unit.kelvin, seeds[0])
    context.applyVelocityConstraints(1e-9)
    masses = np.asarray([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(342)])
    if (system.getNumParticles() != 342 or system.getNumConstraints() != 342
            or not np.isfinite(masses).all() or np.any(masses <= 0)):
        raise ValueError('invalid reference particles, masses or constraints')
    total_mass = float(np.sum(masses))
    target_rows = [system.getConstraintParameters(i) for i in range(system.getNumConstraints())]
    pairs = np.asarray([(int(a), int(b)) for a, b, _ in target_rows], dtype=int)
    lengths = np.asarray([d.value_in_unit(unit.nanometer) for _, _, d in target_rows])
    projection = {'steps': 0, 'maximum_pre_projection_kinetic_kj_mol': 0.,
                  'maximum_post_projection_kinetic_kj_mol': 0.,
                  'method': 'explicit mass-weighted step-end projection; no OpenMM CMMotionRemover'}

    def project(count_step):
        vel = np.asarray(context.getState(getVelocities=True).getVelocities(asNumpy=True)
                         .value_in_unit(unit.nanometer/unit.picosecond))
        if vel.shape != (342, 3) or not np.isfinite(vel).all():
            raise ValueError('invalid reference velocities')
        momentum = np.sum(masses[:, None]*vel, axis=0)
        pre = float(np.dot(momentum, momentum)/(2*total_mass))
        vel -= momentum/total_mass
        residual = np.sum(masses[:, None]*vel, axis=0)
        post = float(np.dot(residual, residual)/(2*total_mass))
        if not math.isfinite(pre) or not math.isfinite(post):
            raise ValueError('invalid reference momentum')
        context.setVelocities(vel*unit.nanometer/unit.picosecond)
        if count_step:
            projection['steps'] += 1
            projection['maximum_pre_projection_kinetic_kj_mol'] = max(projection['maximum_pre_projection_kinetic_kj_mol'], pre)
            projection['maximum_post_projection_kinetic_kj_mol'] = max(projection['maximum_post_projection_kinetic_kj_mol'], post)
        return vel

    velocity = project(False)
    kinetic = float(.5*np.sum(masses[:, None]*velocity**2))
    if not math.isfinite(kinetic) or kinetic <= 0:
        raise ValueError('invalid initial reference kinetic energy')
    velocity *= math.sqrt(303.15/(2*kinetic/(681*R)))
    context.setVelocities(velocity*unit.nanometer/unit.picosecond)
    rows, checkpoints = [], []
    with Path(progress_path).open('x') as progress:
        for step in range(0, total_steps+1):
            if step:
                integrator.step(1)
                project(True)
            if step % sample_interval:
                continue
            capture_force = step in checkpoint_steps
            state = context.getState(getEnergy=True, getPositions=True, getVelocities=True,
                                     getForces=capture_force)
            q = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
            v = np.asarray(state.getVelocities(asNumpy=True).value_in_unit(unit.nanometer/unit.picosecond))
            box_matrix = np.asarray(state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer))
            box = np.diag(box_matrix)
            if (q.shape != (342, 3) or v.shape != q.shape or not np.isfinite(q).all()
                    or not np.isfinite(v).all() or not np.isfinite(box).all()
                    or not np.allclose(box_matrix, np.diag(box), rtol=0, atol=1e-12)):
                raise ValueError('invalid sampled reference state')
            momentum = np.sum(masses[:, None]*v, axis=0)
            translation = float(np.dot(momentum, momentum)/(2*total_mass))
            kinetic = float(.5*np.sum(masses[:, None]*v**2))
            internal = kinetic-translation
            delta = q[pairs[:, 0]]-q[pairs[:, 1]]
            delta -= box*np.rint(delta/box)
            constraint = float(np.max(np.abs(np.linalg.norm(delta, axis=1)/lengths-1)))
            potential = float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
            if (not all(math.isfinite(x) for x in (translation, kinetic, internal, constraint, potential))
                    or internal < 0 or constraint > 1e-4):
                raise ValueError('invalid sampled reference energy or geometry')
            row = {'step': step, 'momentum_da_nm_per_ps': momentum.tolist(),
                   'translation_kinetic_kj_mol': translation, 'velocity_kinetic_kj_mol': kinetic,
                   'internal_temperature_681_dof_k': 2*internal/(681*R), 'potential_kj_mol': potential,
                   'volume_nm3': float(np.prod(box)), 'sampled_constraint_max_relative_error': constraint}
            rows.append(row)
            progress.write(json.dumps(row, allow_nan=False)+'\n')
            if len(rows) % 20 == 0:
                progress.flush()
            if capture_force:
                force = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
                if force.shape != (342, 3) or not np.isfinite(force).all():
                    raise ValueError('invalid reference checkpoint forces')
                checkpoints.append({'step': step, 'positions_nm': q.tolist(), 'box_nm': box.tolist(),
                                    'forces_kj_mol_nm': force.tolist(), 'energy_kj_mol': potential})
        progress.flush()
        os.fsync(progress.fileno())
    if projection['steps'] != total_steps or [f['step'] for f in checkpoints] != list(checkpoint_steps):
        raise ValueError('reference projection or checkpoint schedule is incomplete')
    return rows, checkpoints, projection
