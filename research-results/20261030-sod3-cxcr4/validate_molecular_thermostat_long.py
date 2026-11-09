#!/usr/bin/env python3
"""Compare the molecular-scaling candidate with an independent thermostat sequence."""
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
import validate_molecular_refined_pressure as refined

ROOT, GATE = coupled.ROOT, coupled.GATE
PROTOCOL = GATE/'MOLECULAR_THERMOSTAT_LONG_PROTOCOL.md'
REPORT = GATE/'molecular-thermostat-long.json'
EXAMPLE = ROOT/'examples/phase2_hydrogen_branch_molecular_thermostat.rs'
BINARY = ROOT/'target/debug/examples/phase2_hydrogen_branch_molecular_thermostat'
R = .00831446284161522
LIMITS = {'position_nm': 1e-6, 'velocity_nm_ps': 1e-4, 'force_kj_mol_nm': 1e-5,
          'box_nm': 1e-6, 'pressure_bar': .005, 'bond_error_nm': 1e-8, 'temperature_k': 1e-4}


def temperature(v):
    return float(np.sum(molecular.MASSES[:, None]*v*v)/(12.*R))


def thermostat_factor(v, timestep):
    value = temperature(v)
    if not math.isfinite(value) or value < 1e-10:
        raise ValueError('invalid temperature')
    return float(np.clip(math.sqrt(1.+(6./value-1.)*timestep/1000.), .8, 1.25))


def reference_step(ctx, integrator, q, v, box, timestep):
    h = timestep/1000.
    pressure = refined.refined_pressure(ctx, q, v, box)
    ctx.setVelocities((v*thermostat_factor(v, timestep))*unit.nanometer/unit.picosecond)
    integrator.setCurrentIntegrator(0)
    integrator.step(1)
    projected = refined.vector(ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer), (5, 3))
    factor = 4.5e-5*h/(3.*2.)
    lateral = 1.-factor*(1.-.5*(pressure[0]+pressure[1]))
    normal = 1.-factor*(1.-pressure[2])
    scale = np.array([lateral, lateral, normal])
    if not np.isfinite(scale).all() or np.min(scale) <= 0.:
        raise ValueError('invalid reference scale')
    for group in molecular.GROUPS:
        indices = list(group)
        centroid = np.mean(projected[indices], axis=0)
        projected[indices] += (scale-1.)*centroid
    newbox = box*scale
    refined.set_box(ctx, newbox)
    ctx.setPositions(projected*unit.nanometer)
    integrator.setCurrentIntegrator(1)
    integrator.step(1)
    next_v = refined.vector(ctx.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(
        unit.nanometer/unit.picosecond), (5, 3))
    return projected, next_v, newbox


def run_case(base, cell, timestep):
    result = {'cell_index': cell, 'timestep_fs': timestep, 'steps_completed': 0,
              'maximum': {name: 0. for name in LIMITS}, 'first_failed_step': {},
              'checkpoints': [], 'failure': None}
    try:
        gro = fixture.fixture(cell)
        path = base/f'cell{cell}-{int(timestep)}fs.gro'
        path.write_text(gro)
        result['fixture_sha256'] = hashlib.sha256(gro.encode()).hexdigest()
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1')
        proc = subprocess.run([str(BINARY), str(path), str(timestep)], capture_output=True, text=True,
                              check=True, timeout=120, env=env)
        data = json.loads(proc.stdout)
        if data.get('schema_version') != 1 or data.get('dt_fs') != timestep or len(data.get('frames', [])) != 3001:
            raise ValueError('incorrect identity or incomplete Gumol trajectory')
        first = data['frames'][0]
        q = refined.vector(first['positions_nm'], (5, 3)).copy()
        v = refined.vector(first['velocities_nm_ps'], (5, 3)).copy()
        box = refined.vector(first['box_nm'], (3,)).copy()
        if np.max(np.abs(box-prior.CELLS[cell])) > 1e-12 or not (q[1, 0] > box[0] and q[0, 0] < box[0]):
            raise ValueError('fixture box or initial periodic crossing differs')
        system, integrator, barostat, ctx = refined.reference_context(q, v, box, timestep)
        max_cell = max_scale = max_thermostat = 0.
        min_cutoff_distance = float('inf')
        for step, frame in enumerate(data['frames']):
            if frame['step'] != step:
                raise ValueError('Gumol step mismatch')
            gq, gv = refined.vector(frame['positions_nm'], (5, 3)), refined.vector(frame['velocities_nm_ps'], (5, 3))
            gf, gb = refined.vector(frame['forces_kj_mol_nm'], (5, 3)), refined.vector(frame['box_nm'], (3,))
            gp, gs = refined.vector(frame['pressure_bar'], (3, 3)), refined.vector(frame['applied_scale'], (3, 3))
            gt = float(frame['temperature_k'])
            r = float(np.linalg.norm(molecular.minimum_image(q[0]-q[4], box)))
            min_cutoff_distance = min(min_cutoff_distance, abs(r-.8))
            if abs(r-.8) < 1e-4:
                raise ValueError(f'pair cutoff too close at step {step}')
            pressure = refined.refined_pressure(ctx, q, v, box)
            force = refined.state_force(ctx)
            delta = gq-q
            delta -= box*np.rint(delta/box)
            values = {'position_nm': float(np.max(np.abs(delta))),
                      'velocity_nm_ps': float(np.max(np.abs(gv-v))),
                      'force_kj_mol_nm': float(np.max(np.abs(gf-force))),
                      'box_nm': float(np.max(np.abs(gb-box))),
                      'pressure_bar': float(np.max(np.abs(np.diag(gp)-pressure))),
                      'bond_error_nm': float(max(refined.bond_error(gq, gb), refined.bond_error(q, box))),
                      'temperature_k': abs(gt-temperature(v))}
            for name, value in values.items():
                if not math.isfinite(value):
                    raise ValueError(f'nonfinite {name}')
                result['maximum'][name] = max(result['maximum'][name], value)
                if value >= LIMITS[name] and name not in result['first_failed_step']:
                    result['first_failed_step'][name] = step
            max_cell = max(max_cell, float(np.max(np.abs(gb-prior.CELLS[cell]))))
            max_scale = max(max_scale, float(np.max(np.abs(gs-np.eye(3)))))
            max_thermostat = max(max_thermostat, abs(thermostat_factor(v, timestep)-1.))
            result['steps_completed'] = step
            if step % 300 == 0:
                result['checkpoints'].append({'step': step, 'metrics': values,
                                              'temperature_k': gt, 'reference_temperature_k': temperature(v)})
            if step < 3000:
                q, v, box = reference_step(ctx, integrator, q, v, box, timestep)
        result.update(initial_max_force_kj_mol_nm=float(np.max(np.abs(first['forces_kj_mol_nm']))),
                      initial_max_velocity_nm_ps=float(np.max(np.abs(first['velocities_nm_ps']))),
                      max_cell_change_nm=max_cell, max_scale_change=max_scale,
                      max_thermostat_change=max_thermostat, min_cutoff_distance_nm=min_cutoff_distance)
        result['sensitivity_passed'] = bool(result['initial_max_force_kj_mol_nm'] > 1e-3 and
            result['initial_max_velocity_nm_ps'] > 1e-3 and max_cell > 1e-6 and
            max_scale > 1e-9 and max_thermostat > 1e-8)
        result['passed'] = bool(not result['first_failed_step'] and result['sensitivity_passed'])
    except Exception as exc:
        result['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
        result['passed'] = False
    return result


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    if json.loads(refined.REPORT.read_text())['status'] != 'passed':
        raise ValueError('expected passing refined-pressure reference')
    files = [PROTOCOL, refined.REPORT, Path(__file__).resolve(), Path(refined.__file__).resolve(),
             Path(prior.__file__).resolve(), Path(coupled.__file__).resolve(),
             Path(fixture.__file__).resolve(), Path(molecular.__file__).resolve(), EXAMPLE, BINARY,
             Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve(), ROOT/'Cargo.lock']
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        files += sorted((ROOT/crate/'src').rglob('*.rs'))
    pins = {str(path): coupled.sha(path) for path in files}
    report = {'schema_version': 1, 'kind': 'molecular-thermostat-long', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version, 'numpy_version': np.__version__,
              'limits': LIMITS, 'cases': [], 'failure': None,
              'limitations': 'Synthetic deterministic thermostat timing; no NPT ensemble, production force field, membrane or GPU validation.'}
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-molecular-thermostat-') as name:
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
