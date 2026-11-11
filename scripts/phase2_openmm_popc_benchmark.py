#!/usr/bin/env python3
"""Bounded CPU OpenMM benchmark on the previously checked POPC state."""
import argparse
import json
import math
import os
from pathlib import Path
import platform
import sys
import time

import numpy as np
import phase2
from phase2_membrane_reference import source_system

ROOT = phase2.ROOT
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE / 'openmm-popc-local-benchmark-protocol-v1.json'
BASE = ROOT / 'dev_archive/generated/phase2-recovery-20261110'
CAPTURE = BASE / 'pressure-related-states-20261111/popc/capture.json'
SOURCE_ATTEMPT = BASE / 'pressure-related-states-20261111/manifest.json'
HISTORY = ROOT / 'dev_archive/generated/phase2-hf-popc-pilot-v2-20261110/output/pilot/constraints.jsonl'


def constraint_error(positions, box, indices, targets):
    diff = positions[indices[:, 0]] - positions[indices[:, 1]]
    diff -= box * np.rint(diff / box)
    return float(np.max(np.abs(np.linalg.norm(diff, axis=1) / targets - 1)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--protocol', type=Path, default=PROTOCOL)
    args = parser.parse_args()
    output = args.output.resolve()
    protocol_path = args.protocol.resolve()
    protocol = phase2.load_json(protocol_path.read_text())
    engine = protocol.get('platform', 'CPU')
    if engine not in ('CPU', 'Reference') or protocol.get('schema_version') != 1:
        raise ValueError('unsupported benchmark platform or protocol')
    for path, key in ((CAPTURE, 'capture_sha256'), (HISTORY, 'constraint_history_sha256'),
                      (SOURCE_ATTEMPT, 'source_attempt_sha256')):
        if phase2.sha(path) != protocol[key]:
            raise ValueError(f'benchmark input differs: {path}')
    original = phase2.load_json(SOURCE_ATTEMPT.read_text())
    if original['status'] != 'passed_related_state_checks':
        raise ValueError('source pressure state did not pass its checks')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'],
              'limitations': protocol['interpretation']}
    try:
        import openmm as mm
        from openmm import unit
        from openmm import app
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py', ROOT/'scripts/phase2_membrane_reference.py',
                 protocol_path, CAPTURE, HISTORY, SOURCE_ATTEMPT,
                 ROOT/'dev_archive/generated/phase2-build/full-popc-source/popc-pairs-normalized.prmtop',
                 Path(app.__file__).resolve()]
        report['input_sha256'] = phase2.snapshot_sources(files, output)
        report['environment'] = {'python':sys.version, 'openmm':mm.__version__, 'numpy':np.__version__,
                                 'platform':platform.platform(), 'processor':platform.processor(),
                                 'openmm_platform':engine, 'cpu_threads':1 if engine == 'CPU' else None}
        capture = phase2.load_json(CAPTURE.read_text())
        with HISTORY.open() as stream:
            header = phase2.load_json(next(stream))
        targets = np.asarray(header['targets'], dtype=float)
        indices = targets[:, :2].astype(np.int64)
        lengths_nm = targets[:, 2] / 10.0
        if (capture['atoms'] != protocol['atoms'] or targets.shape != (protocol['constraints'], 3)
                or not np.isfinite(targets).all() or np.any(lengths_nm <= 0)):
            raise ValueError('invalid capture or constraint targets')
        box = np.asarray(capture['box_nm'], dtype=float)
        positions = np.asarray(capture['positions_nm'], dtype=float)
        velocities = np.asarray(capture['velocities_nm_ps'], dtype=float)
        native_forces = np.asarray(capture['forces_kj_mol_nm'], dtype=float)
        if (box.shape != (3,) or np.any(box <= 2)
                or any(a.shape != (protocol['atoms'], 3) or not np.isfinite(a).all()
                       for a in (positions, velocities, native_forces))):
            raise ValueError('invalid source state')
        initial_error = constraint_error(positions, box, indices, lengths_nm)
        if initial_error > 1e-4:
            raise ValueError(f'input constraints exceed limit: {initial_error}')
        started = time.monotonic()
        system = source_system('popc')
        nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
        nb.setNonbondedMethod(mm.NonbondedForce.PME)
        nb.setCutoffDistance(1 * unit.nanometer)
        nb.setPMEParameters(4.5/unit.nanometer, 336, 336, 420)
        nb.setUseDispersionCorrection(True)
        nb.setUseSwitchingFunction(False)
        nb.setExceptionsUsePeriodicBoundaryConditions(True)
        for (i, j), length in zip(indices, lengths_nm):
            system.addConstraint(int(i), int(j), float(length) * unit.nanometer)
        if system.getNumConstraints() != protocol['constraints']:
            raise ValueError('OpenMM constraint count differs')
        system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i]*box[i]))*unit.nanometer for i in range(3)))
        integrator = mm.VerletIntegrator(protocol['timestep_fs'] * unit.femtosecond)
        integrator.setConstraintTolerance(1e-9)
        selected = mm.Platform.getPlatformByName(engine)
        context = (mm.Context(system, integrator, selected, {'Threads':'1'}) if engine == 'CPU'
                   else mm.Context(system, integrator, selected))
        context.setPositions(positions * unit.nanometer)
        context.setVelocities(velocities * unit.nanometer / unit.picosecond)
        report['context_setup_seconds'] = time.monotonic() - started
        started = time.monotonic()
        state = context.getState(getEnergy=True, getForces=True)
        force = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
        error = np.abs(force-native_forces)
        force_failures = int(np.sum(error > .01 + 1e-4*np.abs(force)))
        if not np.isfinite(force).all():
            raise ValueError('nonfinite reference forces')
        alpha, nx, ny, nz = nb.getPMEParametersInContext(context)
        report['initial_validation'] = {
            'force_evaluation_seconds':time.monotonic()-started,
            'force_component_failures':force_failures,
            'force_max_abs_error_kj_mol_nm':float(np.max(error)),
            'initial_constraint_max_relative_error':initial_error,
            'reference_potential_kj_mol':state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
            'native_potential_kj_mol':capture['energy_kj_mol'],
            'pme_alpha_per_nm':float(alpha),
            'pme_grid':[nx, ny, nz],
        }
        if force_failures and not protocol.get('allow_force_screen_failure', False):
            raise ValueError('initial independent CPU/reference force check exceeded limits')
        degrees = 3*protocol['atoms'] - protocol['constraints']
        gas_constant = unit.MOLAR_GAS_CONSTANT_R.value_in_unit(unit.kilojoule_per_mole/unit.kelvin)
        samples = []
        loop_start = time.monotonic()
        with (output/'samples.jsonl').open('x') as stream:
            for step in range(protocol['sample_interval_steps'], protocol['steps']+1, protocol['sample_interval_steps']):
                started = time.monotonic()
                integrator.step(protocol['sample_interval_steps'])
                elapsed = time.monotonic()-started
                state = context.getState(getEnergy=True, getPositions=True)
                q = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
                potential = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
                kinetic = state.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
                error = constraint_error(q, box, indices, lengths_nm)
                if not all(math.isfinite(x) for x in (potential,kinetic,error,elapsed)) or error > 1e-4:
                    raise ValueError(f'nonfinite or invalid benchmark state at step {step}')
                row = {'step':step, 'temperature_k':2*kinetic/(degrees*gas_constant),
                       'potential_kj_mol':potential, 'kinetic_kj_mol':kinetic,
                       'constraint_max_relative_error':error, 'integrator_block_seconds':elapsed,
                       'total_elapsed_seconds':time.monotonic()-loop_start}
                stream.write(json.dumps(row, allow_nan=False)+'\n')
                stream.flush()
                samples.append(row)
                print(f"step {step}: {elapsed:.3f} s per {protocol['sample_interval_steps']} steps", flush=True)
                if time.monotonic()-loop_start > protocol['max_loop_seconds']:
                    raise TimeoutError('benchmark loop wall limit exceeded')
        loop_seconds = time.monotonic()-loop_start
        step_seconds = sum(row['integrator_block_seconds'] for row in samples)/protocol['steps']
        report['measurement'] = {'steps':protocol['steps'], 'simulated_ps':protocol['steps']/1000,
                                 'total_loop_seconds':loop_seconds, 'integrator_seconds_per_step':step_seconds,
                                 'illustrative_ns_per_day_at_1fs':.0864/step_seconds,
                                 'samples':len(samples),
                                 'maximum_sampled_constraint_relative_error':max(row['constraint_max_relative_error'] for row in samples),
                                 'first_sample_temperature_k':samples[0]['temperature_k'],
                                 'last_sample_temperature_k':samples[-1]['temperature_k'],
                                 'sample_scope':f"every {protocol['sample_interval_steps']} completed steps; not every-step constraint validation"}
        if any(phase2.sha(p) != h for p,h in report['input_sha256'].items()):
            raise ValueError('pinned benchmark input changed')
        report['status'] = ('completed_bounded_benchmark_force_screen_failed' if force_failures
                            else 'completed_bounded_' + engine.lower() + '_benchmark')
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps(report, allow_nan=False), flush=True)
    return int(report['status'] not in ('completed_bounded_cpu_benchmark',
                                        'completed_bounded_reference_benchmark'))


if __name__ == '__main__':
    raise SystemExit(main())
