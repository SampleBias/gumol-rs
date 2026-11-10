#!/usr/bin/env python3
"""Observe explicit internal-DOF native and COM-controlled reference water."""
import argparse
import math
import os
from pathlib import Path
import subprocess
import time

import phase2
import phase2_ensemble

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/local-momentum-convention-protocol-v1.json'


def reference_run(fixture, dt, project_each_step=False, projection_stats=None,
                  seeds=(20261211, 20261212, 20261213), platform_name='Reference',
                  pme_settings=None, total_steps=1000, sample_interval=50,
                  checkpoint_steps=(), checkpoints=None):
    import numpy as np
    import openmm as mm
    from openmm import app, unit

    if platform_name not in ('Reference', 'CPU') or total_steps <= 0 or sample_interval <= 0 or total_steps % sample_interval:
        raise ValueError('invalid reference platform or sample schedule')
    if checkpoint_steps and (checkpoints is None or any(step <= 0 or step > total_steps or step % sample_interval for step in checkpoint_steps)):
        raise ValueError('invalid reference checkpoint schedule')
    system = phase2_ensemble.reference_system(fixture, platform_name, constrained=True, pme_settings=pme_settings)
    system.addForce(mm.CMMotionRemover(1))
    barostat = mm.MonteCarloBarostat(1 * unit.bar, 303.15 * unit.kelvin, 25)
    barostat.setRandomNumberSeed(seeds[2])
    system.addForce(barostat)
    integrator = mm.LangevinMiddleIntegrator(303.15 * unit.kelvin, 10 / unit.picosecond,
                                             dt * .001 * unit.picoseconds)
    integrator.setConstraintTolerance(1e-9)
    integrator.setRandomNumberSeed(seeds[1])
    platform = mm.Platform.getPlatformByName(platform_name)
    context = mm.Context(system, integrator, platform, {'Threads': '1'}) if platform_name == 'CPU' else mm.Context(system, integrator, platform)
    restart = app.AmberInpcrdFile(str(fixture / 'tip3p.inpcrd'))
    context.setPeriodicBoxVectors(*restart.boxVectors)
    context.setPositions(restart.positions)
    context.applyConstraints(1e-9)
    context.setVelocitiesToTemperature(303.15 * unit.kelvin, seeds[0])
    context.applyVelocityConstraints(1e-9)
    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(342)])
    if not np.isfinite(masses).all() or np.any(masses <= 0) or system.getNumConstraints() != 342:
        raise ValueError('invalid reference masses or constraint count')
    velocity = np.asarray(context.getState(getVelocities=True).getVelocities(asNumpy=True)
                          .value_in_unit(unit.nanometer / unit.picosecond))
    velocity -= np.sum(masses[:, None] * velocity, axis=0) / np.sum(masses)
    context.setVelocities(velocity * unit.nanometer / unit.picosecond)
    targets = [(int(a), int(b), d.value_in_unit(unit.nanometer)) for a, b, d in
               (system.getConstraintParameters(i) for i in range(system.getNumConstraints()))]
    rows = []
    for step in range(0, total_steps + 1, sample_interval):
        if step:
            if project_each_step:
                for _ in range(sample_interval):
                    integrator.step(1)
                    velocity = np.asarray(context.getState(getVelocities=True).getVelocities(asNumpy=True)
                                          .value_in_unit(unit.nanometer / unit.picosecond))
                    momentum = np.sum(masses[:, None] * velocity, axis=0)
                    com_energy = float(np.dot(momentum, momentum) / (2 * np.sum(masses)))
                    if not math.isfinite(com_energy) or com_energy < 0:
                        raise ValueError('invalid pre-projection momentum')
                    if projection_stats is not None:
                        projection_stats['steps'] += 1
                        projection_stats['maximum_pre_projection_kinetic_kj_mol'] = max(
                            projection_stats['maximum_pre_projection_kinetic_kj_mol'], com_energy)
                    velocity -= momentum / np.sum(masses)
                    context.setVelocities(velocity * unit.nanometer / unit.picosecond)
            else:
                integrator.step(sample_interval)
        capture_forces = step in checkpoint_steps
        state = context.getState(getEnergy=True, getPositions=True, getVelocities=True, getForces=capture_forces)
        velocity = np.asarray(state.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond))
        positions = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
        box = np.diag(state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer))
        momentum = np.sum(masses[:, None] * velocity, axis=0)
        com_energy = float(np.dot(momentum, momentum) / (2 * np.sum(masses)))
        velocity_energy = float(.5 * np.sum(masses[:, None] * velocity**2))
        internal_energy = velocity_energy - com_energy
        geometry = 0.0
        for i, j, distance in targets:
            delta = positions[i] - positions[j]
            delta -= box * np.rint(delta / box)
            geometry = max(geometry, abs(float(np.linalg.norm(delta)) / distance - 1))
        row = {'step': step, 'momentum_da_nm_per_ps': momentum.tolist(),
               'translation_kinetic_kj_mol': com_energy, 'velocity_kinetic_kj_mol': velocity_energy,
               'openmm_reported_kinetic_kj_mol': state.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole),
               'internal_temperature_681_dof_k': 2 * internal_energy / (681 * .00831446261815324),
               'potential_kj_mol': state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
               'volume_nm3': state.getPeriodicBoxVolume().value_in_unit(unit.nanometer**3),
               'sampled_constraint_max_relative_error': geometry}
        if not all(math.isfinite(x) for x in row['momentum_da_nm_per_ps'] + list(row.values())[2:]):
            raise ValueError('non-finite reference sample')
        if internal_energy < 0 or geometry > 1e-4:
            raise ValueError('invalid reference internal energy or sampled constraint geometry')
        rows.append(row)
        if capture_forces:
            forces = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer))
            if not np.isfinite(forces).all():
                raise ValueError('non-finite reference checkpoint forces')
            checkpoints.append({'step': step, 'positions_nm': positions.tolist(), 'box_nm': box.tolist(),
                                'forces_kj_mol_nm': forces.tolist(), 'energy_kj_mol': row['potential_kj_mol']})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    binary, fixture, output = (p.resolve() for p in (args.binary, args.fixture, args.output))
    protocol = phase2.load_json(PROTOCOL.read_text())
    if phase2.sha(fixture / 'manifest.json') != protocol['fixture_manifest_sha256']:
        raise ValueError('fresh fixture manifest differs')
    fixture_manifest = phase2.load_json((fixture / 'manifest.json').read_text())
    if fixture_manifest['status'] != 'prepared-engineering-fixture':
        raise ValueError('fixture preparation did not pass')
    for name, digest in fixture_manifest['output_sha256'].items():
        if phase2.sha(fixture / name) != digest:
            raise ValueError(f'fixture changed: {name}')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import openmm.app as app
    xml = Path(app.__file__).resolve().parent / 'data/amber14/tip3p.xml'
    if phase2.sha(xml) != fixture_manifest['force_field_xml_sha256']:
        raise ValueError('reference XML changed')
    output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_ensemble.py',
             ROOT / 'scripts/phase2_molecular_npt.py', ROOT / 'scripts/phase2_nve.py',
             ROOT / 'examples/phase2_ensemble.rs', PROTOCOL, phase2.PROFILE, binary, xml,
             fixture / 'manifest.json', fixture / 'tip3p.prmtop', fixture / 'tip3p.inpcrd', fixture / 'tip3p.pdb']
    pins = phase2.snapshot_sources(files, output)
    git = lambda *args: subprocess.check_output(['git', '-C', str(ROOT), *args])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    (output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins, 'source_commit': commit,
              'tracked_diff_sha256': phase2.sha(output / 'tracked.patch'), 'reference_versions': versions,
              'cases': [], 'scope': protocol['interpretation']}
    env = {**os.environ, 'RAYON_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
    try:
        for dt in (1, 2):
            directory = output / f'{dt}fs'
            directory.mkdir()
            settings = {'timestep_fs': float(dt), 'warmup_steps': 0, 'sample_steps': 1000,
                        'sample_interval': 50, 'trial_interval': 25, 'volume_change_angstrom3': 100.0,
                        'temperature_k': 303.15, 'csvr_relaxation_fs': 100.0,
                        'velocity_seed': 20261211, 'thermostat_seed': 20261212,
                        'barostat_seed': 20261213, 'pme_spacing_angstrom': 0.25,
                        'lj_energy_shift': True, 'gpu': False}
            phase2.write_json(directory / 'settings.json', settings)
            command = [str(binary), str(fixture / 'tip3p.prmtop'), str(fixture / 'tip3p.inpcrd'),
                       str(directory / 'settings.json'), str(directory), '--internal-dof-momentum']
            case = {'timestep_fs': dt, 'status': 'running', 'command': command}
            report['cases'].append(case)
            started = time.monotonic()
            with (directory / 'stdout.txt').open('x') as stdout, (directory / 'stderr.txt').open('x') as stderr:
                result = subprocess.run(command, stdout=stdout, stderr=stderr, env=env, timeout=600, check=False)
            case.update(native_exit_code=result.returncode, native_elapsed_seconds=time.monotonic()-started)
            if result.returncode:
                raise RuntimeError(f'{dt} fs native case failed; see retained stderr')
            case['history'] = phase2.verify_history(directory / 'constraints.jsonl', 1000)
            if case['history']['constraint_count'] != 342:
                raise ValueError('native constraint count differs')
            capture = phase2.load_json((directory / 'capture.json').read_text())
            native = [phase2.load_json(line) for line in (directory / 'momentum.jsonl').read_text().splitlines()]
            if capture['degrees_of_freedom'] != 681 or capture['completed_steps'] != 1000 or [r['step'] for r in native] != list(range(0, 1001, 50)):
                raise ValueError('native degrees or momentum sample schedule differs')
            if any(not math.isfinite(r['translation_kinetic_kj_mol']) or r['translation_kinetic_kj_mol'] < 0 for r in native):
                raise ValueError('invalid native center-of-mass energy')
            if [f['step'] for f in capture['checkpoints']] != [200, 400, 600, 800, 1000]:
                raise ValueError('native checkpoint schedule differs')
            case['fixed_state_reference'] = phase2_ensemble.numerical_checks(fixture, capture['checkpoints'])
            if not case['fixed_state_reference']['passed']:
                raise ValueError('native independent fixed-state checks failed')
            reference = reference_run(fixture, dt)
            phase2.write_json(directory / 'reference-momentum.json', reference)
            case.update(status='completed', native_momentum_sha256=phase2.sha(directory / 'momentum.jsonl'),
                        reference_momentum_sha256=phase2.sha(directory / 'reference-momentum.json'),
                        native_initial=native[0], native_final=native[-1], reference_initial=reference[0],
                        reference_final=reference[-1],
                        native_max_translation_kj_mol=max(r['translation_kinetic_kj_mol'] for r in native),
                        reference_max_translation_kj_mol=max(r['translation_kinetic_kj_mol'] for r in reference),
                        reference_max_sampled_constraint_error=max(r['sampled_constraint_max_relative_error'] for r in reference))
            print(f'{dt} fs: completed', flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()) or git('diff', '--binary') != diff or git('rev-parse', 'HEAD').decode().strip() != commit:
            raise ValueError('tracked source, pinned input or HEAD changed during run')
        report['status'] = 'bounded_observation_completed'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'bounded_observation_completed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
