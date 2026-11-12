#!/usr/bin/env python3
"""Run a frozen, bounded POPC continuation stage against GROMACS."""
import argparse
import json
import os
from pathlib import Path
import re
import resource
import shutil
import subprocess
import time

import numpy as np
import phase2
from phase2_compare_popc_short_dynamics import (
    AMBER_TOPOLOGY, DATA, GMX, HISTORY, LIBRARY, MDP, PROTOCOL as BASE_PROTOCOL,
    SOURCE_TOPOLOGY, comparison, g96_velocities, run, write_g96,
)
from phase2_membrane_reference import source_system
from phase2_popc_reference_geometry_audit import frame

ROOT = phase2.ROOT
PROTOCOL = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/published-popc-continuation-protocol-v1.json'
RECOVERY = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/published-popc-continuation-recovery-v1.json'
NATIVE = ROOT/'target/release/examples/phase2_popc_short_dynamics'


def series(path, steps, stride):
    data = np.loadtxt(path)
    expected = np.arange(0, steps + 1, stride) * .001
    if (data.shape != (len(expected), 1 + 3*32512) or not np.isfinite(data).all()
            or not np.allclose(data[:, 0], expected, atol=1e-8, rtol=0)):
        raise ValueError(f'invalid sampled trajectory {path}')
    return data[:, 1:].reshape(-1, 32512, 3)


def run_threaded_native(command, directory, protocol, threads):
    env = dict(os.environ, RAYON_NUM_THREADS=str(threads), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    def bound():
        n = protocol['resources']['address_limit_bytes']
        resource.setrlimit(resource.RLIMIT_AS, (n, n))
    started = time.monotonic()
    with (directory/'native.stdout').open('x') as out, (directory/'native.stderr').open('x') as err:
        process = subprocess.run([str(x) for x in command], cwd=directory, env=env,
                                 stdout=out, stderr=err,
                                 timeout=protocol['resources']['wall_limit_seconds_per_worker'],
                                 preexec_fn=bound)
    phase2.write_json(directory/'native-process.json', {'exit_code': process.returncode,
                      'wall_seconds': time.monotonic()-started, 'rayon_threads': threads})
    if process.returncode:
        raise ValueError(f'{directory}/native exited {process.returncode}; see retained stderr')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--steps', type=int, choices=[100, 1000], required=True)
    parser.add_argument('--time-ps', type=int, choices=[100000, 300000, 500000], required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--recover-native', type=Path)
    parser.add_argument('--thread-decision', type=Path)
    args = parser.parse_args()
    protocol = phase2.load_json(PROTOCOL.read_text())
    recovery = phase2.load_json(RECOVERY.read_text())
    base = phase2.load_json(BASE_PROTOCOL.read_text())
    if phase2.sha(BASE_PROTOCOL) != protocol['base_protocol_sha256']:
        raise ValueError('base protocol changed')
    followup = DATA/'short-dynamics-phase-followup-v1/manifest.json'
    if phase2.sha(followup) != protocol['first_phase_followup_sha256']:
        raise ValueError('phase diagnostic changed')
    if base['comparison_limits'] != protocol['comparison_limits']:
        raise ValueError('comparison limits differ from earlier screens')
    for path, key in ((SOURCE_TOPOLOGY, 'source_topology_sha256'),
                      (GMX, 'gromacs_binary_sha256'), (LIBRARY, 'gromacs_library_sha256')):
        if phase2.sha(path) != base[key]:
            raise ValueError(f'original input differs: {path}')
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'time_ps': args.time_ps,
              'steps': args.steps, 'scope': protocol['scope']}
    try:
        import openmm as mm
        from openmm import unit
        rec_path = DATA/'reconstructed-v1/manifest.json'
        rec = phase2.load_json(rec_path.read_text())
        coord = DATA/'reconstructed-v1'/str(args.time_ps)/'frame.inpcrd'
        row = next(x for x in rec['cases'] if x['time_ps'] == args.time_ps)
        if not row['passed'] or phase2.sha(coord) != row['outputs']['frame.inpcrd']:
            raise ValueError('reconstructed coordinates changed')
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                 ROOT/'scripts/phase2_compare_popc_short_dynamics.py',
                 ROOT/'scripts/phase2_membrane_reference.py',
                 ROOT/'examples/phase2_popc_short_dynamics.rs', ROOT/'Cargo.lock',
                 PROTOCOL, RECOVERY, BASE_PROTOCOL, followup, rec_path, coord, AMBER_TOPOLOGY,
                 SOURCE_TOPOLOGY, HISTORY, GMX, LIBRARY.resolve(), NATIVE,
                 DATA/f'frame-{args.time_ps}ps.g96']
        threads = 1
        if args.thread_decision is not None:
            decision_path = args.thread_decision.resolve()
            decision = phase2.load_json(decision_path.read_text())
            pilot_protocol = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/published-popc-same-state-pilot-protocol-v1.json'
            if (args.steps != 1000 or args.time_ps != 100000 or args.recover_native is not None
                    or decision.get('status') != 'thread_measurement_complete'
                    or decision.get('selected_threads') not in (1, 4)
                    or decision['input_sha256'].get(str(pilot_protocol)) != phase2.sha(pilot_protocol)
                    or decision['input_sha256'].get(str(NATIVE)) != phase2.sha(NATIVE)
                    or decision['input_sha256'].get(str(coord)) != phase2.sha(coord)):
                raise ValueError('invalid pilot thread decision')
            threads = decision['selected_threads']
            files.extend([pilot_protocol, decision_path])
        report['native_threads'] = threads
        original_native = None
        if args.recover_native is not None:
            original_native = args.recover_native.resolve()
            original_manifest = original_native.parent/'manifest.json'
            if (args.time_ps != recovery['time_ps'] or args.steps != recovery['steps']
                    or phase2.sha(original_manifest) != recovery['failed_manifest_sha256']):
                raise ValueError('recovery stage or retained failed manifest differs')
            old = phase2.load_json(original_manifest.read_text())
            if (old['status'] != 'failed' or 'grompp exited 1' not in old['failure']
                    or old['native_geometry']['status'] != 'passed'):
                raise ValueError('original outcome differs')
            for path in (PROTOCOL, coord, AMBER_TOPOLOGY, NATIVE,
                         ROOT/'examples/phase2_popc_short_dynamics.rs'):
                if old['input_sha256'].get(str(path)) != phase2.sha(path):
                    raise ValueError(f'original native input differs: {path}')
            for name, digest in recovery['native_files_sha256'].items():
                if phase2.sha(original_native/name) != digest:
                    raise ValueError(f'recovered native output differs: {name}')
            if phase2.load_json((original_native/'native-process.json').read_text())['exit_code'] != 0:
                raise ValueError('original native process did not complete')
            phase2.verify_history(original_native/'constraints.jsonl', args.steps)
            files.extend([original_manifest, *[original_native/name for name in recovery['native_files_sha256']]])
        pins = phase2.snapshot_sources(files, output)
        report['input_sha256'] = pins
        native = output/'native'
        native.mkdir()
        seed = protocol['seeds'][protocol['frames_ps'].index(args.time_ps)]
        if original_native is None:
            command = [NATIVE, AMBER_TOPOLOGY, coord, native, str(seed), str(args.steps)]
            if args.thread_decision is None:
                run(command, native, 'native', protocol)
            else:
                run_threaded_native(command, native, protocol, threads)
        else:
            for name, digest in recovery['native_files_sha256'].items():
                shutil.copyfile(original_native/name, native/name)
                if phase2.sha(native/name) != digest:
                    raise ValueError(f'recovered native copy differs: {name}')
            report['recovered_native_from'] = str(original_native)
        report['native_geometry'] = phase2.verify_history(native/'constraints.jsonl', args.steps)
        initial = phase2.load_json((native/'state-0.json').read_text())
        q, v, force, box = (np.asarray(initial[k], dtype=float) for k in
                            ('positions_nm', 'velocities_nm_ps', 'forces_kj_mol_nm', 'box_nm'))
        if (q.shape != (32512, 3) or v.shape != q.shape or force.shape != q.shape or box.shape != (3,)
                or not all(np.isfinite(a).all() for a in (q, v, force, box))):
            raise ValueError('invalid initial native state')
        source = source_system('popc')
        system = mm.System()
        masses = []
        for i in range(source.getNumParticles()):
            mass = source.getParticleMass(i)
            system.addParticle(mass)
            masses.append(mass.value_in_unit(unit.dalton))
        masses = np.asarray(masses)
        if masses.shape != (32512,) or np.any(masses <= 0):
            raise ValueError('invalid particle masses')
        with HISTORY.open() as stream:
            targets = np.asarray(phase2.load_json(next(stream))['targets'])
        if targets.shape != (25856, 3):
            raise ValueError('unexpected constraint targets')
        pairs, lengths = targets[:, :2].astype(int), targets[:, 2]/10
        for (a, b), length in zip(pairs, lengths):
            system.addConstraint(int(a), int(b), float(length)*unit.nanometer)
        system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i]*box[i]))*unit.nanometer for i in range(3)))
        integrator = mm.VerletIntegrator(.001*unit.picosecond)
        context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
        context.setPositions(q*unit.nanometer)
        context.setVelocities((v - .0005*force/masses[:, None])*unit.nanometer/unit.picosecond)
        context.applyVelocityConstraints(1e-10)
        adjusted = np.asarray(context.getState(getVelocities=True).getVelocities(asNumpy=True)
                              .value_in_unit(unit.nanometer/unit.picosecond))
        del context, integrator
        gmx = output/'gromacs'
        gmx.mkdir()
        handoff = gmx/'initial.g96'
        write_g96(DATA/f'frame-{args.time_ps}ps.g96', q, adjusted, box, handoff)
        qr, _, br = frame(handoff)
        if (np.max(np.abs(qr-q)) > 1e-9 or np.max(np.abs(br-box)) > 1e-9
                or np.max(np.abs(g96_velocities(handoff)-adjusted)) > 1e-9):
            raise ValueError('G96 handoff roundtrip failed')
        stride = protocol['output_interval_steps']
        mdp = MDP.replace('nsteps = 10', f'nsteps = {args.steps}')
        for item in ('nstxout', 'nstvout', 'nstfout', 'nstenergy'):
            mdp = mdp.replace(f'{item} = 1\n', f'{item} = {stride}\n')
        (gmx/'settings.mdp').write_text(mdp)
        (gmx/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
        run([GMX, 'grompp', '-f', 'settings.mdp', '-c', 'initial.g96', '-p', SOURCE_TOPOLOGY,
             '-o', 'run.tpr', '-po', 'processed.mdp', '-pp', 'processed.top',
             '-maxwarn', str(recovery['maxwarn'])],
            gmx, 'grompp', protocol)
        warnings = (gmx/'grompp.stderr').read_text()
        if (len(re.findall(r'^WARNING\s+\d+\s+\[', warnings, re.MULTILINE)) != 1
                or recovery['warning'] not in warnings):
            raise ValueError('GROMACS preprocessing did not emit exactly the expected COM warning')
        report['grompp_expected_warning'] = recovery['warning']
        run([GMX, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-ntmpi', '1', '-ntomp', '1',
             '-nb', 'cpu', '-noconfout'], gmx, 'mdrun', protocol)
        run([GMX, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-ox', 'positions.xvg',
             '-ov', 'velocities.xvg', '-of', 'forces.xvg', '-xvg', 'none', '-fp'],
            gmx, 'traj', protocol, '0\n')
        qg, vg, fg = (series(gmx/f'{field}.xvg', args.steps, stride)
                      for field in ('positions', 'velocities', 'forces'))
        geometry = []
        for pos in qg:
            delta = pos[pairs[:, 0]]-pos[pairs[:, 1]]
            delta -= box*np.rint(delta/box)
            geometry.append(float(np.max(np.abs(np.linalg.norm(delta, axis=1)/lengths-1))))
        limits = protocol['comparison_limits']
        checks = []
        for step in (x for x in protocol['comparison_steps'] if x <= args.steps):
            state = phase2.load_json((native/f'state-{step}.json').read_text())
            nq, nv, nf = (np.asarray(state[k], dtype=float) for k in
                          ('positions_nm', 'velocities_nm_ps', 'forces_kj_mol_nm'))
            index = step//stride
            delta = nq-qg[index]
            delta -= box*np.rint(delta/box)
            fc = comparison(nf, fg[index], limits['force_component_absolute_kj_mol_nm'],
                            limits['force_component_relative'])
            row = {'step': step, 'position_max_abs_nm': float(np.max(np.abs(delta))),
                   'velocity_max_abs_nm_ps': float(np.max(np.abs(nv-vg[index]))),
                   'force_comparison_on_separate_trajectories': fc,
                   'native_temperature_k': state['temperature_k']}
            row['passed'] = (row['position_max_abs_nm'] <= limits['position_max_abs_nm']
                             and row['velocity_max_abs_nm_ps'] <= limits['velocity_max_abs_nm_ps']
                             and fc['components_above_limit'] == 0)
            checks.append(row)
        report['checks'] = checks
        report['gromacs_sampled_geometry'] = {'interval_steps': stride,
                                               'frames': len(geometry),
                                               'maximum_relative_error': max(geometry)}
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('input changed during stage')
        passed = all(x['passed'] for x in checks) and max(geometry) <= limits['constraint_relative']
        report['status'] = 'continuation_screens_passed' if passed else 'continuation_screens_unresolved'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'checks', 'gromacs_sampled_geometry')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
