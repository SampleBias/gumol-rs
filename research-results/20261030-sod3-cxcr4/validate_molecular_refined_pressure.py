#!/usr/bin/env python3
"""Compare the actual opt-in molecular barostat with an OpenMM reference."""
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import openmm as mm
from openmm import unit

import fullstep_pressure_reference as prior
import validate_coupled_constraint_pressure as coupled
import validate_hydrogen_branch_gmx_settings as fixture
import validate_molecular_pressure_reference as molecular

ROOT, GATE = coupled.ROOT, coupled.GATE
PROTOCOL = GATE/'MOLECULAR_BAROSTAT_CANDIDATE_PROTOCOL.md'
FOLLOWUP = GATE/'MOLECULAR_INTEGRATED_REFERENCE_PROTOCOL.md'
REFINED_PROTOCOL = GATE/'MOLECULAR_REFINED_PRESSURE_PROTOCOL.md'
DRIFT_REPORT = GATE/'molecular-drift-stage.json'
FIRST_REPORT = GATE/'molecular-barostat-candidate.json'
INTEGRATED_REPORT = GATE/'molecular-integrated-reference.json'
REPORT = GATE/'molecular-refined-pressure.json'
EXAMPLE = ROOT/'examples/phase2_hydrogen_branch_molecular.rs'
BINARY = ROOT/'target/debug/examples/phase2_hydrogen_branch_molecular'
MASSES = molecular.MASSES
LIMITS = {'position_nm': 1e-6, 'velocity_nm_ps': 1e-4, 'force_kj_mol_nm': 1e-5,
          'box_nm': 1e-6, 'pressure_bar': .005, 'bond_error_nm': 1e-8,
          'builtin_vs_refined_pressure_bar': .005}


def vector(value, shape):
    value = np.asarray(value, dtype=float)
    if value.shape != shape or not np.isfinite(value).all():
        raise ValueError(f'nonfinite or invalid array, expected {shape}')
    return value


def set_box(ctx, box):
    ctx.setPeriodicBoxVectors(mm.Vec3(box[0], 0., 0.)*unit.nanometer,
                              mm.Vec3(0., box[1], 0.)*unit.nanometer,
                              mm.Vec3(0., 0., box[2])*unit.nanometer)


def state_force(ctx):
    return vector(ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
        unit.kilojoule_per_mole/unit.nanometer), (5, 3))


def refined_pressure(ctx, q, v, box):
    epsilon = 1e-5
    kinetic = molecular.molecular_kinetic(v)
    pressure = np.zeros(3)
    for axis in range(3):
        energies = []
        volumes = []
        for sign in (1., -1.):
            altered, trial_box = molecular.scaled(q, box, axis, sign*epsilon)
            set_box(ctx, trial_box)
            ctx.setPositions(altered*unit.nanometer)
            energy = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            if not math.isfinite(energy):
                raise ValueError('nonfinite reference energy under strain')
            energies.append(energy)
            volumes.append(float(np.prod(trial_box)))
        pressure[axis] = (kinetic[axis]/np.prod(box)-(energies[0]-energies[1])/(volumes[0]-volumes[1]))*prior.CONVERSION
    set_box(ctx, box)
    ctx.setPositions(q*unit.nanometer)
    state = ctx.getState(getPositions=True, getVelocities=True)
    restored = vector(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer), (5, 3))
    restored_v = vector(state.getVelocities(asNumpy=True).value_in_unit(unit.nanometer/unit.picosecond), (5, 3))
    restored_box = np.array([[value for value in vec] for vec in state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)])
    if np.max(np.abs(restored-q)) > 1e-12 or np.max(np.abs(restored_v-v)) > 1e-12 or np.max(np.abs(restored_box-np.diag(box))) > 1e-12:
        raise ValueError('reference state did not restore after strain probes')
    return pressure


def reference_context(q, v, box, timestep):
    base, old_integrator, old_barostat, old_context = molecular.context(q, v, box)
    system = mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(base))
    for i in range(system.getNumConstraints()):
        p1, p2, _ = system.getConstraintParameters(i)
        system.setConstraintParameters(i, p1, p2, .109*unit.nanometer)
    barostat = next(force for force in system.getForces() if isinstance(force, mm.MonteCarloAnisotropicBarostat))
    h = timestep/1000.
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
    compound = mm.CompoundIntegrator()
    compound.addIntegrator(drift)
    compound.addIntegrator(finish)
    ctx = mm.Context(system, compound, mm.Platform.getPlatformByName('Reference'))
    ctx.setPositions(q*unit.nanometer)
    ctx.setVelocities(v*unit.nanometer/unit.picosecond)
    if tuple(tuple(group) for group in ctx.getMolecules()) != molecular.GROUPS:
        raise ValueError('reference molecule grouping differs')
    return system, compound, barostat, ctx


def reference_step(ctx, integrator, barostat, q, v, box, timestep):
    h = timestep/1000.
    force = state_force(ctx)
    pressure = refined_pressure(ctx, q, v, box)
    integrator.setCurrentIntegrator(0)
    integrator.step(1)
    drift_state = ctx.getState(getPositions=True, getVelocities=True)
    projected = vector(drift_state.getPositions(asNumpy=True).value_in_unit(unit.nanometer), (5, 3))
    factor = .003*h/(3.*1.3)
    lateral = 1.-factor*(110.-.5*(pressure[0]+pressure[1]))
    normal = 1.-factor*(90.-pressure[2])
    scale = np.array([lateral, lateral, normal])
    if not np.isfinite(scale).all() or np.min(scale) <= 0:
        raise ValueError('invalid reference scale')
    for group in molecular.GROUPS:
        indices = list(group)
        centroid = np.mean(projected[indices], axis=0)
        projected[indices] += (scale-1.)*centroid
    newbox = box*scale
    set_box(ctx, newbox)
    ctx.setPositions(projected*unit.nanometer)
    integrator.setCurrentIntegrator(1)
    integrator.step(1)
    next_velocity = vector(ctx.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(
        unit.nanometer/unit.picosecond), (5, 3))
    return projected, next_velocity, newbox, pressure, force, scale


def bond_error(q, box):
    return max(abs(np.linalg.norm(molecular.minimum_image(q[i]-q[0], box))-.109) for i in (1, 2, 3))


def run_case(base, cell, timestep):
    result = {'cell_index': cell, 'timestep_fs': timestep, 'steps_completed': 0,
              'maximum': {name: 0. for name in LIMITS}, 'first_failed_step': {},
              'checkpoints': [], 'failure': None}
    try:
        gro = fixture.fixture(cell)
        path = base/f'cell{cell}-{int(timestep)}fs.gro'
        path.write_text(gro)
        result['fixture_gro'] = gro
        result['fixture_sha256'] = hashlib.sha256(gro.encode()).hexdigest()
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1')
        proc = subprocess.run([str(BINARY), str(path), str(timestep)], capture_output=True, text=True,
                              check=True, timeout=120, env=env)
        data = json.loads(proc.stdout)
        if data.get('schema_version') != 1 or data.get('dt_fs') != timestep or len(data.get('frames', [])) != 1001:
            raise ValueError('incorrect Gumol identity or incomplete trajectory')
        first = data['frames'][0]
        q = vector(first['positions_nm'], (5, 3)).copy()
        v = vector(first['velocities_nm_ps'], (5, 3)).copy()
        box = vector(first['box_nm'], (3,)).copy()
        if np.max(np.abs(box-prior.CELLS[cell])) > 1e-12 or not (q[1, 0] > box[0] and q[0, 0] < box[0]):
            raise ValueError('fixture box or initial periodic crossing differs')
        system, integrator, barostat, ctx = reference_context(q, v, box, timestep)
        v_reference = vector(ctx.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(
            unit.nanometer/unit.picosecond), (5, 3))
        if np.max(np.abs(v_reference-v)) > 1e-9:
            raise ValueError('reference initialization altered velocities')
        max_cell_change = 0.
        max_scale_change = 0.
        for step, frame in enumerate(data['frames']):
            if frame['step'] != step:
                raise ValueError('Gumol step identity mismatch')
            gq, gv = vector(frame['positions_nm'], (5, 3)), vector(frame['velocities_nm_ps'], (5, 3))
            gf, gb = vector(frame['forces_kj_mol_nm'], (5, 3)), vector(frame['box_nm'], (3,))
            gp = vector(frame['pressure_bar'], (3, 3))
            gs = vector(frame['applied_scale'], (3, 3))
            force = state_force(ctx)
            pressure = refined_pressure(ctx, q, v, box)
            builtin_pressure = molecular.vector_pressure(barostat, ctx)
            delta = gq-q
            delta -= box*np.rint(delta/box)
            metrics = {'position_nm': float(np.max(np.abs(delta))),
                       'velocity_nm_ps': float(np.max(np.abs(gv-v))),
                       'force_kj_mol_nm': float(np.max(np.abs(gf-force))),
                       'box_nm': float(np.max(np.abs(gb-box))),
                       'pressure_bar': float(np.max(np.abs(np.diag(gp)-pressure))),
                       'builtin_vs_refined_pressure_bar': float(np.max(np.abs(builtin_pressure-pressure))),
                       'bond_error_nm': float(max(bond_error(gq, gb), bond_error(q, box)))}
            for name, value in metrics.items():
                if not math.isfinite(value):
                    raise ValueError(f'nonfinite {name}')
                result['maximum'][name] = max(result['maximum'][name], value)
                if value >= LIMITS[name] and name not in result['first_failed_step']:
                    result['first_failed_step'][name] = step
            max_cell_change = max(max_cell_change, float(np.max(np.abs(gb-prior.CELLS[cell]))))
            max_scale_change = max(max_scale_change, float(np.max(np.abs(gs-np.eye(3)))))
            result['steps_completed'] = step
            if step % 100 == 0:
                result['checkpoints'].append({'step': step, 'metrics': metrics,
                                              'gumol_pressure_bar': np.diag(gp).tolist(),
                                              'reference_pressure_bar': pressure.tolist()})
            if step < 1000:
                q, v, box, _, _, _ = reference_step(ctx, integrator, barostat, q, v, box, timestep)
        result['initial_max_force_kj_mol_nm'] = float(np.max(np.abs(first['forces_kj_mol_nm'])))
        result['initial_max_velocity_nm_ps'] = float(np.max(np.abs(first['velocities_nm_ps'])))
        result['max_cell_change_nm'] = max_cell_change
        result['max_scale_change'] = max_scale_change
        result['sensitivity_passed'] = bool(result['initial_max_force_kj_mol_nm'] > 1e-3 and
            result['initial_max_velocity_nm_ps'] > 1e-3 and max_cell_change > 1e-6 and max_scale_change > 1e-6)
        result['passed'] = bool(not result['first_failed_step'] and result['sensitivity_passed'])
    except Exception as exc:
        result['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
        result['passed'] = False
    return result


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    if (json.loads(FIRST_REPORT.read_text())['status'] != 'failed' or
        json.loads(INTEGRATED_REPORT.read_text())['status'] != 'failed' or
        json.loads(DRIFT_REPORT.read_text())['status'] != 'complete'):
        raise ValueError('expected failed trajectory and completed stage investigation')
    files = [PROTOCOL, FOLLOWUP, REFINED_PROTOCOL, FIRST_REPORT, INTEGRATED_REPORT, DRIFT_REPORT,
             GATE/'MOLECULAR_PRESSURE_REFERENCE_PROTOCOL.md', molecular.REPORT,
             Path(__file__).resolve(), Path(prior.__file__).resolve(), Path(coupled.__file__).resolve(),
             Path(fixture.__file__).resolve(), Path(molecular.__file__).resolve(), EXAMPLE, BINARY,
             Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve(), ROOT/'Cargo.lock']
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        files += sorted((ROOT/crate/'src').rglob('*.rs'))
    pins = {str(path): coupled.sha(path) for path in files}
    report = {'schema_version': 1, 'kind': 'molecular-barostat-candidate', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version, 'numpy_version': np.__version__,
              'limits': LIMITS, 'cases': [], 'failure': None,
              'limitations': 'Synthetic shared feedback law; no thermostat, production ensemble, membrane or GPU validation.'}
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-molecular-barostat-') as name:
            base = Path(name)
            for cell in (0, 1):
                for timestep in (1., 2.):
                    case = run_case(base, cell, timestep)
                    report['cases'].append(case)
                    print(json.dumps({'cell': cell, 'timestep_fs': timestep, 'steps': case['steps_completed'],
                                      'passed': case['passed'], 'failure': case['failure']}), flush=True)
        if any(coupled.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input or executable changed during validation')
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
