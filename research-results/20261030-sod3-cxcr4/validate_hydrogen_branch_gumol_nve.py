#!/usr/bin/env python3
"""Compare actual Gumol constrained NVE against OpenMM Reference."""
import json
import math
import os
from pathlib import Path
import subprocess

import numpy as np
import openmm as mm
from openmm import unit

import validate_coupled_constraint_pressure as coupled
import fullstep_pressure_reference as prior

ROOT = coupled.ROOT
GATE = coupled.GATE
PROTOCOL = GATE / 'HYDROGEN_BRANCH_GUMOL_NVE_PROTOCOL.md'
REPORT = GATE / 'hydrogen-branch-gumol-nve.json'
BINARY = ROOT / 'target/debug/examples/phase2_hydrogen_branch_nve'
EXAMPLE = ROOT / 'examples/phase2_hydrogen_branch_nve.rs'
MASSES = np.array([12., 1., 1., 1., 12.])
LENGTH = float(np.float32(.109))
LIMITS = {'position_nm': 1e-5, 'velocity_nm_ps': 1e-4, 'force_kj_mol_nm': 1e-4,
          'potential_kj_mol': 1e-5, 'bond_error_nm': 1e-8,
          'gumol_energy_drift_kj_mol': 5e-4, 'reference_energy_drift_kj_mol': 5e-4}


def valid_array(value, shape):
    result = np.asarray(value, dtype=float)
    if result.shape != shape or not np.isfinite(result).all():
        raise ValueError(f'invalid or nonfinite frame array, expected {shape}')
    return result


def metric(result, name, value, step):
    if not math.isfinite(value):
        raise ValueError(f'nonfinite {name}')
    result['maximum'][name] = max(result['maximum'][name], value)
    if value >= LIMITS[name] and name not in result['first_failed_step']:
        result['first_failed_step'][name] = step


def reference_context(box, dt, q, v):
    system = mm.System()
    for mass in MASSES:
        system.addParticle(float(mass) * unit.dalton)
    for h in (1, 2, 3):
        system.addConstraint(0, h, LENGTH * unit.nanometer)
    for axis in range(3):
        if box[axis] <= 1.6:
            raise ValueError('cell too small for cutoff')
    system.setDefaultPeriodicBoxVectors(mm.Vec3(box[0], 0., 0.), mm.Vec3(0., box[1], 0.), mm.Vec3(0., 0., box[2]))
    force = mm.CustomNonbondedForce('4*epsilon*((sigma/r)^12-(sigma/r)^6); sigma=0.3; epsilon=0.4')
    force.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    force.setCutoffDistance(.8 * unit.nanometer)
    force.setUseLongRangeCorrection(False)
    for _ in MASSES:
        force.addParticle([])
    force.addInteractionGroup({0}, {4})
    system.addForce(force)
    integrator = mm.CustomIntegrator(dt * unit.picoseconds)
    integrator.setConstraintTolerance(1e-12)
    integrator.addPerDofVariable('trial', 0.)
    integrator.addComputePerDof('v', 'v+0.5*dt*f/m')
    integrator.addComputePerDof('x', 'x+dt*v')
    integrator.addComputePerDof('trial', 'x')
    integrator.addConstrainPositions()
    integrator.addComputePerDof('v', 'v+(x-trial)/dt')
    integrator.addComputePerDof('v', 'v+0.5*dt*f/m')
    integrator.addConstrainVelocities()
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    context.setPositions(q * unit.nanometer)
    context.setVelocities(v * unit.nanometer / unit.picosecond)
    return system, integrator, context


def run_case(cell, timestep):
    result = {'cell_index': cell, 'timestep_fs': timestep, 'steps_completed': 0,
              'maximum': {k: 0. for k in LIMITS}, 'first_failed_step': {},
              'checkpoints': [], 'failure': None}
    try:
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1')
        process = subprocess.run([str(BINARY), str(timestep), str(cell)], env=env,
                                 capture_output=True, text=True, check=True, timeout=120)
        data = json.loads(process.stdout)
        if data.get('schema_version') != 1 or data.get('cell_index') != cell or data.get('timestep_fs') != timestep:
            raise ValueError('unexpected Gumol run identity')
        frames = data['frames']
        if len(frames) != 2001:
            raise ValueError('incomplete Gumol trajectory')
        q0 = valid_array(frames[0]['positions_nm'], (5, 3))
        v0 = valid_array(frames[0]['velocities_nm_ps'], (5, 3))
        box = prior.CELLS[cell].copy()
        if not (q0[1, 0] > box[0] and q0[0, 0] < box[0]):
            raise ValueError('branch does not cross periodic boundary')
        system, integrator, context = reference_context(box, timestep/1000., q0, v0)
        gumol_initial = reference_initial = None
        for step, frame in enumerate(frames):
            if frame['step'] != step:
                raise ValueError('misaligned Gumol frame')
            q = valid_array(frame['positions_nm'], (5, 3))
            v = valid_array(frame['velocities_nm_ps'], (5, 3))
            f = valid_array(frame['forces_kj_mol_nm'], (5, 3))
            potential = float(frame['potential_kj_mol'])
            kinetic = float(frame['kinetic_kj_mol'])
            if not math.isfinite(potential + kinetic):
                raise ValueError('nonfinite Gumol energy')
            state = context.getState(getPositions=True, getVelocities=True, getForces=True, getEnergy=True)
            rq = valid_array(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer), (5, 3))
            rv = valid_array(state.getVelocities(asNumpy=True).value_in_unit(unit.nanometer/unit.picosecond), (5, 3))
            rf = valid_array(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer), (5, 3))
            rp = float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
            rk = float(state.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole))
            if step == 0:
                gumol_initial, reference_initial = potential+kinetic, rp+rk
                result['initial_max_force_kj_mol_nm'] = float(np.max(np.abs(f)))
            bond_error = max(abs(float(np.linalg.norm((arr[h]-arr[0]) - box*np.rint((arr[h]-arr[0])/box)))-LENGTH)
                             for arr in (q, rq) for h in (1, 2, 3))
            values = {'position_nm': float(np.max(np.abs(q-rq))),
                      'velocity_nm_ps': float(np.max(np.abs(v-rv))),
                      'force_kj_mol_nm': float(np.max(np.abs(f-rf))),
                      'potential_kj_mol': abs(potential-rp), 'bond_error_nm': bond_error,
                      'gumol_energy_drift_kj_mol': abs(potential+kinetic-gumol_initial),
                      'reference_energy_drift_kj_mol': abs(rp+rk-reference_initial)}
            for name, value in values.items():
                metric(result, name, value, step)
            result['steps_completed'] = step
            if step % 100 == 0:
                result['checkpoints'].append({'step': step, 'metrics': values})
            if step != 2000:
                integrator.step(1)
        result['passed'] = bool(not result['first_failed_step'] and result['initial_max_force_kj_mol_nm'] > 1e-3)
    except Exception as exc:
        result['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
        result['passed'] = False
    return result


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    files = [PROTOCOL, EXAMPLE, BINARY, Path(__file__).resolve(), Path(prior.__file__).resolve(),
             Path(coupled.__file__).resolve(), ROOT/'Cargo.lock', Path(mm.__file__).resolve(),
             Path(mm._openmm.__file__).resolve()]
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        files += sorted((ROOT/crate/'src').rglob('*.rs'))
    pins = {str(p): coupled.sha(p) for p in files}
    report = {'schema_version': 1, 'kind': 'gumol-hydrogen-branch-nve', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version, 'numpy_version': np.__version__,
              'limits': LIMITS, 'cases': [], 'failure': None,
              'limitations': 'Small synthetic CPU NVE only; no pressure, thermostat, production force field, GPU or membrane validation.'}
    try:
        for cell in (0, 1):
            for dt in (1., 2.):
                case = run_case(cell, dt)
                report['cases'].append(case)
                print(json.dumps({'cell': cell, 'timestep_fs': dt, 'steps': case['steps_completed'],
                                  'passed': case['passed'], 'failure': case['failure']}), flush=True)
        if any(coupled.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input or binary changed during comparison')
        report['status'] = 'passed' if len(report['cases']) == 4 and all(c['passed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
