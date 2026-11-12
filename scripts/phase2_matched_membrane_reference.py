#!/usr/bin/env python3
"""Independently propagate membrane pressure trajectories with a shared schedule."""
import argparse
import json
import math
from pathlib import Path
import resource
import sys

import numpy as np
import phase2
import phase2_geometry as geometry
from phase2_fresh_membrane_pressure import BASE, GATE, RECOVERY, ROOT, run
from phase2_membrane_reference import source_system

PROTOCOL = GATE/'matched-membrane-pressure-trajectory-v1.json'
CAPTURE = RECOVERY/'matched-membrane-native-v1'


def set_box(context, box, mm, unit):
    context.setPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i]*box[i]))*unit.nanometer for i in range(3)))


def worker(kind, level, output, protocol):
    import openmm as mm
    from openmm import unit
    capture = phase2.load_json((CAPTURE/kind/'native/capture.json').read_text())
    with (CAPTURE/kind/'native/constraints.jsonl').open() as stream:
        header = phase2.load_json(next(stream))
    targets = np.asarray(header['targets'], dtype=float)
    count = capture['atoms']
    if targets.shape != (capture['constraints'], 3):
        raise ValueError('native constraint target count differs')
    pairs, lengths = targets[:, :2].astype(int), targets[:, 2]/10
    system = source_system(kind)
    if system.getNumParticles() != count or system.getNumConstraints() != 0:
        raise ValueError('reference system identity differs')
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nb.setNonbondedMethod(mm.NonbondedForce.PME)
    nb.setCutoffDistance(1*unit.nanometer)
    nb.setPMEParameters(4.5/unit.nanometer, *protocol['reference_meshes'][level])
    nb.setUseDispersionCorrection(True)
    nb.setUseSwitchingFunction(False)
    nb.setExceptionsUsePeriodicBoundaryConditions(True)
    bonds = []
    for force in system.getForces():
        if isinstance(force, mm.HarmonicBondForce):
            for i in range(force.getNumBonds()):
                a, b, *_ = force.getBondParameters(i)
                bonds.append((int(a), int(b)))
    for (a, b), length in zip(pairs, lengths):
        system.addConstraint(int(a), int(b), float(length)*unit.nanometer)
    initial = capture['initial']
    q, v, box = (np.asarray(initial[k], dtype=float) for k in
                 ('positions_nm', 'velocities_nm_ps', 'box_nm'))
    if (q.shape != (count, 3) or v.shape != q.shape or box.shape != (3,)
            or not all(np.isfinite(a).all() for a in (q, v, box))):
        raise ValueError('invalid initial phase space')
    system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i]*box[i]))*unit.nanometer for i in range(3)))
    integrator = mm.CustomIntegrator(protocol['timestep_fs']/1000*unit.picosecond)
    integrator.setConstraintTolerance(1e-10)
    integrator.addPerDofVariable('trial', 0.)
    integrator.addComputePerDof('v', 'v+0.5*dt*f/m')
    integrator.addComputePerDof('x', 'x+dt*v')
    integrator.addComputePerDof('trial', 'x')
    integrator.addConstrainPositions()
    integrator.addComputePerDof('v', 'v+(x-trial)/dt')
    integrator.addComputePerDof('v', 'v+0.5*dt*f/m')
    integrator.addConstrainVelocities()
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    set_box(context, box, mm, unit)
    context.setPositions(q*unit.nanometer)
    context.setVelocities(v*unit.nanometer/unit.picosecond)
    initial_force = np.asarray(context.getState(getForces=True).getForces(asNumpy=True)
                               .value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
    if initial_force.shape != (count, 3) or not np.isfinite(initial_force).all():
        raise ValueError('invalid initial reference forces')
    np.save(output/'initial-forces.npy', initial_force)
    if level == 'coarse':
        return {'kind': kind, 'level': level, 'initial_force_only': True}

    def read_state():
        state = context.getState(getPositions=True, getVelocities=True, getEnergy=True)
        qx = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
        vx = np.asarray(state.getVelocities(asNumpy=True).value_in_unit(unit.nanometer/unit.picosecond))
        cell = np.asarray(state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer))
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if (qx.shape != (count, 3) or vx.shape != qx.shape or cell.shape != (3, 3)
                or not all(np.isfinite(x).all() for x in (qx, vx, cell)) or not math.isfinite(energy)
                or not np.allclose(cell, np.diag(np.diag(cell)), atol=1e-12, rtol=0)):
            raise ValueError('invalid propagated reference state')
        return qx, vx, np.diag(cell).copy(), float(energy)

    rows = []
    for trial in capture['trials']:
        integrator.step(1)
        q, v, box, old_energy = read_state()
        alpha = float(trial['thermostat_multiplier'])
        if not math.isfinite(alpha) or alpha <= 0:
            raise ValueError('invalid shared thermostat multiplier')
        v *= alpha
        context.setVelocities(v*unit.nanometer/unit.picosecond)
        whole, owners = geometry.whole_molecules(q, box, bonds)
        molecules = int(np.max(owners))+1
        if molecules != capture['molecules']:
            raise ValueError('independent molecule count differs')
        centroid = np.zeros((molecules, 3))
        np.add.at(centroid, owners, whole)
        centroid /= np.bincount(owners)[:, None]
        native_scale = np.asarray(trial['scale'], dtype=float)
        if native_scale.shape != (3,) or not np.isfinite(native_scale).all():
            raise ValueError('invalid proposal scale')
        if abs(native_scale[2]-1) < 1e-14 and abs(native_scale[0]-native_scale[1]) < 1e-14:
            axis = 'lateral'
        elif abs(native_scale[0]-1) < 1e-14 and abs(native_scale[1]-1) < 1e-14:
            axis = 'normal'
        else:
            raise ValueError('proposal axis differs')
        delta_volume = float(trial['proposed_volume_nm3']-trial['old_volume_nm3'])
        old_volume = float(np.prod(box))
        ratio = (old_volume+delta_volume)/old_volume
        if not math.isfinite(ratio) or ratio <= 0:
            raise ValueError('invalid volume proposal')
        scale = np.array([math.sqrt(ratio), math.sqrt(ratio), 1.]) if axis == 'lateral' else np.array([1., 1., ratio])
        proposed_box = box*scale
        if np.min(proposed_box) <= 2:
            raise ValueError('proposed cell violates cutoff')
        proposed_q = whole + (centroid*(scale-1))[owners]
        set_box(context, proposed_box, mm, unit)
        context.setPositions(proposed_q*unit.nanometer)
        new_energy = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if not math.isfinite(new_energy):
            raise ValueError('invalid proposed reference energy')
        new_volume = float(np.prod(proposed_box))
        delta_energy = float(new_energy-old_energy)
        cost = ((delta_energy+.0602214076*(new_volume-old_volume))
                /(.00831446261815324*protocol['temperature_k']) - molecules*math.log(new_volume/old_volume))
        uniform = float(trial['uniform'])
        if not 0 <= uniform < 1:
            raise ValueError('invalid shared acceptance variate')
        accepted = bool(cost <= 0 or uniform == 0 or math.log(uniform) < -cost)
        if not accepted:
            set_box(context, box, mm, unit)
            context.setPositions(q*unit.nanometer)
        q_ref, v_ref, box_ref, _ = read_state()
        native = trial['state']
        q_native, v_native, box_native = (np.asarray(native[k], dtype=float) for k in
                                          ('positions_nm', 'velocities_nm_ps', 'box_nm'))
        dq = q_ref-q_native
        dq -= box_ref*np.rint(dq/box_ref)
        bond = q_ref[pairs[:, 0]]-q_ref[pairs[:, 1]]
        bond -= box_ref*np.rint(bond/box_ref)
        geometry_error = float(np.max(np.abs(np.linalg.norm(bond, axis=1)/lengths-1)))
        row = {'step': trial['step'], 'axis': axis, 'native_accepted': trial['accepted'],
               'reference_accepted': accepted, 'decision_matches': accepted == trial['accepted'],
               'position_max_abs_nm': float(np.max(np.abs(dq))),
               'velocity_max_abs_nm_ps': float(np.max(np.abs(v_ref-v_native))),
               'box_max_abs_nm': float(np.max(np.abs(box_ref-box_native))),
               'reference_maximum_relative_constraint_error': geometry_error,
               'reference_energy_change_kj_mol': delta_energy,
               'energy_change_error_kj_mol': abs(delta_energy-float(trial['energy_change_kj_mol'])),
               'energy_change_limit_kj_mol': protocol['limits']['energy_change_absolute_kj_mol']
                   + protocol['limits']['energy_change_relative']*abs(delta_energy),
               'reference_cost': cost, 'cost_error': abs(cost-float(trial['cost']))}
        limits = protocol['limits']
        row['passed'] = (row['decision_matches'] and row['position_max_abs_nm'] <= limits['position_max_abs_nm']
                         and row['velocity_max_abs_nm_ps'] <= limits['velocity_max_abs_nm_ps']
                         and row['box_max_abs_nm'] <= limits['box_max_abs_nm']
                         and geometry_error <= limits['constraint_relative']
                         and row['energy_change_error_kj_mol'] <= row['energy_change_limit_kj_mol']
                         and row['cost_error'] <= limits['cost_absolute'])
        rows.append(row)
    return {'kind': kind, 'level': level, 'steps': rows, 'platform': 'Reference',
            'interpretation': protocol['limitations']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--worker', choices=['coarse', 'fine'])
    parser.add_argument('--kind', choices=['popc', 'walp'])
    args = parser.parse_args()
    output = args.output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    if args.worker:
        if args.kind is None:
            parser.error('--kind is required with --worker')
        memory = protocol['resources']['address_limit_bytes']
        resource.setrlimit(resource.RLIMIT_AS, (memory, memory))
        print(json.dumps(worker(args.kind, args.worker, output, protocol), allow_nan=False), flush=True)
        return 0
    capture_path = CAPTURE/'manifest.json'
    capture = phase2.load_json(capture_path.read_text())
    if (capture['status'] != 'native_trajectories_and_schedules_captured'
            or capture['input_sha256'].get(str(PROTOCOL)) != phase2.sha(PROTOCOL)):
        raise ValueError('native capture or protocol prerequisite differs')
    for kind in ('popc', 'walp'):
        for name in ('capture.json', 'constraints.jsonl'):
            path = CAPTURE/kind/'native'/name
            if phase2.sha(path) != capture['output_sha256'][str(path.relative_to(CAPTURE))]:
                raise ValueError(f'native capture differs: {path}')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'], 'cases': []}
    try:
        from openmm import app
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py', ROOT/'scripts/phase2_geometry.py',
                 ROOT/'scripts/phase2_membrane_reference.py', ROOT/'scripts/phase2_fresh_membrane_pressure.py',
                 PROTOCOL, capture_path, BASE/'full-popc-source/popc-pairs-normalized.prmtop',
                 BASE/'walp-assembly-1/mapping.json',
                 ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb',
                 Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml',
                 *[CAPTURE/kind/'native'/name for kind in ('popc', 'walp') for name in ('capture.json', 'constraints.jsonl')]]
        pins = phase2.snapshot_sources(files, output)
        report['input_sha256'] = pins
        resources, limits = protocol['resources'], protocol['limits']
        for kind in ('popc', 'walp'):
            case_dir = output/kind
            case_dir.mkdir()
            refs = {}
            for level in ('coarse', 'fine'):
                path = case_dir/level
                refs[level] = run([sys.executable, Path(__file__).resolve(), '--output', path,
                                   '--worker', level, '--kind', kind], path,
                                  resources['wall_limit_seconds_per_reference'], resources['address_limit_bytes'])
            coarse, fine = (np.load(case_dir/level/'initial-forces.npy') for level in ('coarse', 'fine'))
            native = phase2.load_json((CAPTURE/kind/'native/capture.json').read_text())
            actual = np.asarray(native['initial_forces_kj_mol_nm'])
            force_failures = int(np.sum(np.abs(actual-fine) > limits['same_state_force_absolute_kj_mol_nm']
                                       +limits['same_state_force_relative']*np.abs(fine)))
            mesh_failures = int(np.sum(np.abs(coarse-fine) > limits['mesh_force_absolute_kj_mol_nm']
                                      +limits['mesh_force_relative']*np.abs(fine)))
            geometry_result = next(x['geometry'] for x in capture['cases'] if x['kind'] == kind)
            checks = refs['fine']['steps']
            if len(checks) != protocol['steps'] or [r['step'] for r in checks] != list(range(1, protocol['steps']+1)):
                raise ValueError('reference trajectory is incomplete')
            case = {'kind': kind, 'native_geometry': geometry_result,
                    'same_state_initial_force_failures': force_failures,
                    'initial_mesh_convergence_failures': mesh_failures,
                    'steps': checks, 'passed': force_failures == 0 and mesh_failures == 0
                    and all(r['passed'] for r in checks)}
            report['cases'].append(case)
            phase2.write_json(case_dir/'result.json', case)
            print(json.dumps({'kind': kind, 'passed': case['passed'],
                              'steps_passed': sum(r['passed'] for r in checks),
                              'decisions_matched': sum(r['decision_matches'] for r in checks),
                              'position_max_abs_nm': max(r['position_max_abs_nm'] for r in checks),
                              'velocity_max_abs_nm_ps': max(r['velocity_max_abs_nm_ps'] for r in checks),
                              'box_max_abs_nm': max(r['box_max_abs_nm'] for r in checks)}), flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('reference input changed')
        report['status'] = 'matched_pressure_trajectory_checks_passed' if all(c['passed'] for c in report['cases']) else 'matched_pressure_trajectory_checks_unresolved'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
