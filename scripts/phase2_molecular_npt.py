#!/usr/bin/env python3
"""Independent same-state checks of bounded molecular Metropolis/CSVR trials."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

import phase2
from phase2_nve import limit_memory

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/molecular-mc-protocol.json'


def capture_process(command, out, err, env, timeout, gpu, apply_cpu_address_limit=True):
    """Bound wall time and measure this child's actual peak RSS with wait4.

    CUDA reserves virtual address ranges unrelated to physical memory usage;
    the CPU worker's RLIMIT_AS is deliberately not applied to GPU captures.
    """
    child = subprocess.Popen(command, stdout=out, stderr=err, env=env,
                             preexec_fn=None if gpu or not apply_cpu_address_limit else limit_memory)
    start = time.monotonic()
    while True:
        pid, status, usage = os.wait4(child.pid, os.WNOHANG)
        if pid:
            break
        if time.monotonic() - start >= timeout:
            child.kill()
            _, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
            raise TimeoutError('capture exceeded its prospective wall-time limit')
        time.sleep(.05)
    child.returncode = os.waitstatus_to_exitcode(status)
    return child.returncode, usage.ru_maxrss


def reference(fixture, capture):
    import numpy as np
    import openmm as mm
    from openmm import app, unit

    protocol = phase2.load_json(PROTOCOL.read_text())
    data = phase2.load_json(capture.read_text())
    if data['completed_steps'] != 1000 or len(data['trials']) != 40 or data['trial_interval'] != 25:
        raise ValueError('incomplete molecular pressure capture')
    pdb = app.PDBFile(str(fixture / 'tip3p.pdb'))
    ff = app.ForceField('amber14/tip3p.xml')
    system = ff.createSystem(pdb.topology, nonbondedMethod=app.Ewald, nonbondedCutoff=.7 * unit.nanometer,
                            ewaldErrorTolerance=1e-10, rigidWater=False, constraints=None,
                            removeCMMotion=False)
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nb.setUseDispersionCorrection(False)
    nb.setUseSwitchingFunction(False)
    if system.getNumParticles() != 342 or nb.getNumExceptions() != 342:
        raise ValueError('independent reference identity differs')
    rigid = ff.createSystem(pdb.topology, rigidWater=True, flexibleConstraints=True, removeCMMotion=False)
    targets = [rigid.getConstraintParameters(i) for i in range(rigid.getNumConstraints())]
    if len(targets) != 342:
        raise ValueError('reference rigid-water targets differ')
    integrator = mm.VerletIntegrator(.001 * unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))

    def state(q, box):
        context.setPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i] * box[i])) * unit.nanometer for i in range(3)))
        context.setPositions(q * unit.nanometer)
        state = context.getState(getEnergy=True, getForces=True)
        return (state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
                np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)))

    def translate(q, scale):
        waters = q.reshape(114, 3, 3)
        return (waters + (scale - 1) * np.mean(waters, axis=1)[:, None, :]).reshape(342, 3)

    failures, checks, accepted, lateral, maximum_geometry = [], [], 0, 0, 0.
    for index, frame in enumerate(data['trials']):
        if type(frame['accepted']) is not bool or frame['step'] != 25 * (index + 1):
            raise ValueError('proposal identity or ordering differs')
        q, box, scale = (np.asarray(frame[key], dtype=float) for key in ('positions_nm', 'box_nm', 'scale'))
        actual_forces = np.asarray(frame['forces_kj_mol_nm'], dtype=float)
        if q.shape != (342, 3) or actual_forces.shape != (342, 3) or box.shape != (3,) or scale.shape != (3,):
            raise ValueError('incorrect state shape')
        if not all(np.isfinite(v).all() for v in (q, box, scale, actual_forces)) or min(box) <= 1.4 or min(scale) <= 0:
            raise ValueError('nonfinite or cutoff-invalid trial state')
        # Reconstruct each water independently using the saved cell.
        waters = q.reshape(114, 3, 3).copy()
        for site in (1, 2):
            delta = waters[:, site] - waters[:, 0]
            delta -= box * np.rint(delta / box)
            waters[:, site] = waters[:, 0] + delta
        q = waters.reshape(342, 3)
        for a, b, target in targets:
            delta = q[a] - q[b]
            delta -= box * np.rint(delta / box)
            maximum_geometry = max(maximum_geometry, abs(float(np.linalg.norm(delta)) / target.value_in_unit(unit.nanometer) - 1))
        energy, forces = state(q, box)
        force_error = np.abs(actual_forces - forces)
        force_failures = int(np.sum(force_error > .01 + 1e-4 * np.abs(forces)))
        if frame['accepted']:
            old_q, old_box, new_q, new_box = translate(q, 1 / scale), box / scale, q, box
            old_energy, _ = state(old_q, old_box)
            new_energy = energy
            accepted += 1
        else:
            old_q, old_box, new_q, new_box = q, box, translate(q, scale), box * scale
            old_energy = energy
            new_energy, _ = state(new_q, new_box)
        if abs(scale[2] - 1.) < 1e-14 and abs(scale[0] - scale[1]) < 1e-14:
            lateral += 1
        elif abs(scale[0] - 1.) > 1e-14 or abs(scale[1] - 1.) > 1e-14:
            raise ValueError('proposal is not semi-isotropic')
        old_volume, new_volume = float(np.prod(old_box)), float(np.prod(new_box))
        if abs(old_volume - frame['old_volume_nm3']) > 1e-10 or abs(new_volume - frame['proposed_volume_nm3']) > 1e-10:
            raise ValueError('trial volume does not match reconstructed cells')
        delta_energy = new_energy - old_energy
        cost = (delta_energy + .0602214076 * (new_volume - old_volume)) / (.00831446261815324 * 303.15)
        cost -= 114 * math.log(new_volume / old_volume)
        actual_cost = phase2.number(frame['cost'], 'cost', lower=-math.inf)
        actual_delta = phase2.number(frame['energy_change_kj_mol'], 'energy change', lower=-math.inf)
        uniform = phase2.number(frame['uniform'], 'acceptance variate', upper=1.)
        if uniform == 1.:
            raise ValueError('invalid acceptance variate')
        decision = cost <= 0 or (uniform == 0 or math.log(uniform) < -cost)
        energy_error, cost_error = abs(actual_delta - delta_energy), abs(actual_cost - cost)
        passed = (force_failures == 0 and energy_error <= .01 + 1e-5 * abs(delta_energy)
                  and cost_error <= protocol['dimensionless_cost_limit'] and bool(decision) == frame['accepted'])
        check = {'step': frame['step'], 'passed': passed, 'force_components_over_limit': force_failures,
                 'maximum_force_error_kj_mol_nm': float(np.max(force_error)),
                 'energy_change_error_kj_mol': energy_error, 'dimensionless_cost_error': cost_error,
                 'reference_accepted': bool(decision), 'gumol_accepted': frame['accepted']}
        checks.append(check)
        if not passed:
            failures.append(check)
    passed = not failures and 0 < accepted < 40 and 0 < lateral < 40 and maximum_geometry <= 1e-4
    return {'passed': passed, 'accepted': accepted, 'rejected': 40 - accepted,
            'lateral_trials': lateral, 'normal_trials': 40 - lateral,
            'maximum_saved_geometry_error': maximum_geometry, 'failed_checks': failures, 'checks': checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixture', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--binary', type=Path)
    parser.add_argument('--gpu', action='store_true')
    parser.add_argument('--reference-worker', type=int, choices=(1, 2))
    args = parser.parse_args()
    args.fixture, args.output = args.fixture.resolve(), args.output.resolve()
    if args.reference_worker:
        limit_memory()
        print(json.dumps(reference(args.fixture, args.output / f'{args.reference_worker}fs.json'), allow_nan=False))
        return 0
    if not args.binary:
        parser.error('--binary is required')
    binary = args.binary.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'cases': [],
              'scope': 'Conditional trial decisions and saved geometry; long-time and membrane sampling remain open'}
    try:
        fixture = phase2.load_json((args.fixture / 'manifest.json').read_text())
        protocol = phase2.load_json(PROTOCOL.read_text())
        if fixture['status'] != 'prepared-engineering-fixture' or phase2.sha(args.fixture / 'manifest.json') != protocol['fixture_manifest_sha256']:
            raise ValueError('fixture differs from the prospective protocol')
        for name, digest in fixture['output_sha256'].items():
            if phase2.sha(args.fixture / name) != digest:
                raise ValueError('fixture bytes changed')
        phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
        files = [Path(__file__).resolve(), Path(phase2.__file__).resolve(), PROTOCOL, binary,
                 ROOT / 'scripts/phase2_nve.py',
                 ROOT / 'examples/phase2_molecular_npt.rs', ROOT / 'Cargo.lock',
                 ROOT / 'gumol-sim/src/md/monte_carlo_barostat.rs',
                 ROOT / 'gumol-sim/src/md/molecular_dynamics.rs', ROOT / 'gumol-sim/src/md/integrators.rs',
                 ROOT / 'gumol-sim/src/md/constraints.rs', ROOT / 'gumol-sim/src/md/thermostats.rs',
                 ROOT / 'gumol-sim/src/md/molecular_scaling.rs']
        if args.gpu:
            files.append(PROTOCOL.with_name('molecular-mc-gpu-protocol.json'))
            files.append(PROTOCOL.with_name('molecular-mc-gpu-address-space-followup.json'))
        pins = phase2.snapshot_sources(files, args.output)
        report['input_sha256'] = pins
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        for dt in (1, 2):
            case = {'timestep_fs': dt, 'status': 'failed'}
            report['cases'].append(case)
            history = args.output / f'{dt}fs.constraints.jsonl'
            command = [str(binary), str(args.fixture / 'tip3p.prmtop'), str(args.fixture / 'tip3p.inpcrd'), str(dt), str(history)]
            if args.gpu:
                command.append('--gpu')
            case['command'] = command
            start = time.monotonic()
            capture = args.output / f'{dt}fs.json'
            with capture.open('x') as out, (args.output / f'{dt}fs.capture.stderr').open('x') as err:
                exit_code, peak_rss = capture_process(command, out, err, env,
                                                     protocol['capture_timeout_seconds'], args.gpu)
            case['capture_seconds'] = time.monotonic() - start
            case['capture_peak_rss_kib'] = peak_rss
            case['capture_address_space_limit_bytes'] = None if args.gpu else 2 * 1024**3
            if exit_code:
                raise ValueError(f'{dt} fs capture failed with exit {exit_code}')
            case['geometry_history'] = phase2.verify_history(history, 1000)
            command = [sys.executable, str(Path(__file__).resolve()), '--fixture', str(args.fixture),
                       '--output', str(args.output), '--reference-worker', str(dt)]
            start = time.monotonic()
            result = subprocess.run(command, capture_output=True, text=True, env=env,
                                    timeout=protocol['reference_timeout_seconds'], check=False)
            (args.output / f'{dt}fs.reference.stderr').write_text(result.stderr)
            case['reference_seconds'] = time.monotonic() - start
            if result.returncode:
                raise ValueError(f'{dt} fs independent reference failed: {result.stderr[-2000:]}')
            case['reference'] = phase2.load_json(result.stdout)
            data = phase2.load_json(capture.read_text())
            if args.gpu:
                expected = 1 + 1000 + case['reference']['accepted'] + 40
                device = data.get('device')
                if not device or device.get('required') is not True or device.get('minimum_atoms_override') != 342 or device.get('pair_stats') != [expected, 0, 0] or device.get('coulomb_stats') != [expected, 0, 0]:
                    raise ValueError('required GPU evaluations, refreshes or no-fallback counters differ')
                case['device'] = device
            elif data.get('device') is not None:
                raise ValueError('CPU comparison unexpectedly used a GPU')
            case['capture_sha256'] = phase2.sha(capture)
            if not case['reference']['passed']:
                raise ValueError(f'{dt} fs independent trial comparison failed')
            case['status'] = 'passed'
        if any(phase2.sha(p) != pins[str(p)] for p in files):
            raise ValueError('input changed during molecular pressure validation')
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(args.output / 'manifest.json', report)
    print(json.dumps({key: report[key] for key in ('status', 'failure', 'scope')}))
    return int(report['status'] != 'passed')


if __name__ == '__main__':
    raise SystemExit(main())
