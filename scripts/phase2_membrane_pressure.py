#!/usr/bin/env python3
"""Bounded independent full-membrane molecular pressure comparisons."""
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
import phase2
import phase2_geometry as geometry
from phase2_membrane_reference import source_system

ROOT = phase2.ROOT
BASE = ROOT / 'dev_archive/generated/phase2-build'
DURABLE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = DURABLE / 'membrane-pressure-protocol-v1.json'
CONVERSION = 16.60538783


def record_queue_state(output, status, **details):
    """Preserve each queue transition without overwriting earlier evidence."""
    if status not in ('queued', 'running'):
        raise ValueError('unsupported pressure queue state')
    name = 'queue.json' if status == 'queued' else 'queue-running.json'
    phase2.write_json(output / name, {'status': status, **details})


def recovery_ensemble_completed(report):
    """Require every recovery worker to complete; unresolved statistics are allowed."""
    cases = report.get('cases', [])
    expected = {(dt, replica) for dt in (1, 2) for replica in (1, 2, 3)}
    return (report.get('status') in ('engineering_screens_passed_qualification_open',
                                     'completed_engineering_investigation_ensemble_unresolved')
            and len(cases) == 6
            and {(case.get('timestep_fs'), case.get('replica')) for case in cases} == expected
            and all(case.get('status') == 'completed' and case.get('worker_exit_code') == 0
                    and case.get('worker_timed_out') is False for case in cases))


def pair_energy(r, charge_i, charge_j, sigma_i, sigma_j, epsilon_i, epsilon_j):
    sigma = (sigma_i + sigma_j) / 2
    s6 = (sigma / r)**6
    return (4 * math.sqrt(epsilon_i * epsilon_j) * (s6*s6 - s6)
            + 138.935456 * charge_i * charge_j * math.erfc(4.5*r) / r)


def baseline_adjustment(inside, plus_inside, minus_inside, plus_pair, minus_pair):
    return ((int(inside) - int(plus_inside)) * plus_pair
            - (int(inside) - int(minus_inside)) * minus_pair)


def corrections(whole, centers, box, parameters, exceptions, strains, neighbors=None):
    """Conservatively enumerate cutoff crossings for all three diagonal strains."""
    result = {(axis, strain): [] for axis in range(3) for strain in strains}
    charge, sigma, epsilon = parameters.T
    if neighbors is None:
        neighbors = ((i, slice(i+1, None)) for i in range(len(whole)-1))
    for i, others in neighbors:
        raw = whole[others] - whole[i]
        shifts = centers[others] - centers[i]
        lattice = np.rint(raw / box)
        distance = np.linalg.norm(raw - box*lattice, axis=1)
        active = ((charge[i] != 0) & (charge[others] != 0)) | ((epsilon[i] != 0) & (epsilon[others] != 0))
        for axis in range(3):
            bound = max(strains) * np.abs(shifts[:, axis] - lattice[:, axis]*box[axis])
            if np.max(bound, initial=0.) >= np.min(box)/2 - 1. - 1e-8:
                raise ValueError('cannot certify cutoff candidate bound')
            candidates = np.flatnonzero(active & (np.abs(distance-1.) <= bound+1e-12))
            for offset in candidates:
                j = i+1+int(offset) if isinstance(others, slice) else int(others[offset])
                if (i, j) in exceptions:
                    continue
                if abs(distance[offset]-1.) <= 1e-12:
                    raise ValueError('ambiguous baseline cutoff membership')
                inside = distance[offset] < 1.
                for strain in strains:
                    radii = []
                    for sign in (1., -1.):
                        delta = raw[offset].copy()
                        cell = box.copy()
                        delta[axis] += sign*strain*shifts[offset, axis]
                        cell[axis] *= 1+sign*strain
                        delta -= cell*np.rint(delta/cell)
                        radii.append(float(np.linalg.norm(delta)))
                    rp, rm = radii
                    if inside == (rp < 1.) and inside == (rm < 1.):
                        continue
                    up = pair_energy(rp, charge[i], charge[j], sigma[i], sigma[j], epsilon[i], epsilon[j])
                    um = pair_energy(rm, charge[i], charge[j], sigma[i], sigma[j], epsilon[i], epsilon[j])
                    result[axis, strain].append({'atoms': [i, j], 'baseline_nm': float(distance[offset]),
                        'endpoint_nm': radii, 'difference_adjustment_kj_mol': baseline_adjustment(inside, rp < 1., rm < 1., up, um)})
    return result


def reference(kind, capture, grid, protocol):
    return reference_pressure(source_system(kind), capture, grid, protocol)


def configure_reference_pme(system, grid):
    import openmm as mm
    from openmm import unit
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nb.setNonbondedMethod(mm.NonbondedForce.PME)
    nb.setCutoffDistance(1*unit.nanometer)
    nb.setPMEParameters(4.5/unit.nanometer, *grid)
    nb.setUseDispersionCorrection(True)
    nb.setUseSwitchingFunction(False)
    nb.setExceptionsUsePeriodicBoundaryConditions(True)
    return nb


def reference_pressure(system, capture, grid, protocol, neighbor_search=None):
    import openmm as mm
    from openmm import unit
    nb = configure_reference_pme(system, grid)
    q, v, box, actual_force = (np.asarray(capture[k], dtype=float) for k in
                              ('positions_nm', 'velocities_nm_ps', 'box_nm', 'forces_kj_mol_nm'))
    n = system.getNumParticles()
    if q.shape != (n, 3) or v.shape != q.shape or actual_force.shape != q.shape or box.shape != (3,):
        raise ValueError('pressure frame shape differs')
    if not all(np.isfinite(a).all() for a in (q, v, box, actual_force)) or np.min(box) <= 2:
        raise ValueError('invalid pressure frame values')
    bonds = []
    for f in system.getForces():
        if isinstance(f, mm.HarmonicBondForce):
            for j in range(f.getNumBonds()):
                a, b, *_ = f.getBondParameters(j)
                bonds.append((int(a), int(b)))
    whole, owners = geometry.whole_molecules(q, box, bonds)
    count = int(np.max(owners))+1
    if count != capture['molecules']:
        raise ValueError('independent molecule count differs')
    centroids = np.zeros((count, 3))
    np.add.at(centroids, owners, whole)
    centroids /= np.bincount(owners)[:, None]
    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(n)])
    if not np.isfinite(masses).all() or np.min(masses) <= 0:
        raise ValueError('invalid reference masses')
    momenta = np.zeros((count, 3))
    np.add.at(momenta, owners, masses[:, None]*v)
    group_masses = np.bincount(owners, weights=masses)
    kinetic = np.sum(momenta**2/group_masses[:, None], axis=0)
    params = np.array([[charge.value_in_unit(unit.elementary_charge), sigma.value_in_unit(unit.nanometer),
                        epsilon.value_in_unit(unit.kilojoule_per_mole)]
                       for charge, sigma, epsilon in (nb.getParticleParameters(i) for i in range(n))])
    if not np.isfinite(params).all() or np.any(params[:, 1:] < 0):
        raise ValueError('invalid reference nonbonded parameters')
    exceptions = {tuple(sorted(map(int, nb.getExceptionParameters(j)[:2]))) for j in range(nb.getNumExceptions())}
    centers = centroids[owners]
    neighbors = neighbor_search(whole, centers, box, protocol['strains']) if neighbor_search else None
    correction = corrections(whole, centers, box, params, exceptions, protocol['strains'], neighbors)
    # Release the geometry work arrays before OpenMM allocates the full reciprocal grid.
    del neighbors, centers, params, exceptions, masses, momenta, group_masses, bonds
    system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i]*box[i]))*unit.nanometer for i in range(3)))
    integrator = mm.VerletIntegrator(.001*unit.picosecond)
    ctx = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))

    def evaluate(positions, cell, forces=False):
        ctx.setPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i]*cell[i]))*unit.nanometer for i in range(3)))
        ctx.setPositions(positions*unit.nanometer)
        state = ctx.getState(getEnergy=True, getForces=forces)
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        force = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)) if forces else None
        if not math.isfinite(energy) or (forces and not np.isfinite(force).all()):
            raise ValueError('nonfinite reference evaluation')
        return energy, force

    baseline, force = evaluate(q, box, True)
    whole_energy, _ = evaluate(whole, box)
    if abs(baseline-whole_energy) > protocol['limits']['image_energy_invariance_kj_mol']:
        raise ValueError('whole-molecule imaging changes reference energy')
    axes = []
    for axis in range(3):
        estimates = []
        for strain in protocol['strains']:
            energies = []
            for sign in (1., -1.):
                positions, cell = whole.copy(), box.copy()
                positions[:, axis] += sign*strain*centroids[owners, axis]
                cell[axis] *= 1+sign*strain
                energies.append(evaluate(positions, cell)[0])
            pairs = correction[axis, strain]
            adjustment = math.fsum(p['difference_adjustment_kj_mol'] for p in pairs)
            denominator = 2*strain*np.prod(box)
            raw = (kinetic[axis]/np.prod(box) - (energies[0]-energies[1])/denominator)*CONVERSION
            corrected = raw - adjustment/denominator*CONVERSION
            estimates.append({'strain': strain, 'energy_kj_mol': energies, 'raw_pressure_bar': float(raw),
                              'pressure_bar': float(corrected), 'cutoff_crossing_pairs': pairs})
        axes.append({'axis': axis, 'molecular_kinetic_kj_mol': float(kinetic[axis]), 'estimates': estimates})
    return {'atoms': n, 'molecules': count, 'grid': grid, 'energy_kj_mol': baseline, 'axes': axes}, force


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--worker', choices=['coarse', 'fine'])
    parser.add_argument('--kind', choices=['popc', 'walp'])
    parser.add_argument('--capture', type=Path)
    gate = parser.add_mutually_exclusive_group(required=True)
    gate.add_argument('--after-native', type=Path)
    gate.add_argument('--after-recovery-ensemble', type=Path)
    parser.add_argument('--popc-heating', type=Path, default=BASE/'popc-heating-1')
    parser.add_argument('--walp-heating', type=Path, default=BASE/'walp-heating-1')
    parser.add_argument('--protocol', type=Path, default=PROTOCOL)
    args = parser.parse_args()
    args.output = args.output.resolve()
    args.protocol = args.protocol.resolve()
    protocol = phase2.load_json(args.protocol.read_text())
    baseline = phase2.load_json(PROTOCOL.read_text())
    for key in baseline:
        if key != 'resource' and protocol.get(key) != baseline[key]:
            raise ValueError(f'protocol {key} differs from implemented pressure baseline')
    for key, value in baseline['resource'].items():
        if key not in ('queue_wall_limit_seconds', 'start_gate') and protocol['resource'].get(key) != value:
            raise ValueError(f'protocol resource {key} differs from implemented pressure baseline')
    if protocol['resource']['queue_wall_limit_seconds'] <= 0:
        raise ValueError('queue wall limit must be positive')
    if args.worker:
        resource.setrlimit(resource.RLIMIT_AS, (protocol['resource']['address_limit_bytes'],)*2)
        result, forces = reference(args.kind, phase2.load_json(args.capture.read_text()), protocol['reference_grids'][args.worker], protocol)
        np.save(args.output/'forces.npy', forces)
        print(json.dumps(result, allow_nan=False))
        return 0
    args.binary = args.binary.resolve()
    if args.after_native is not None:
        args.after_native = args.after_native.resolve()
    if args.after_recovery_ensemble is not None:
        args.after_recovery_ensemble = args.after_recovery_ensemble.resolve()
    heating_dirs = [args.popc_heating.resolve(), args.walp_heating.resolve()]
    args.output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'cases': [], 'scope': protocol['scope']}
    try:
        from openmm import app
        early_files = [Path(__file__).resolve(), Path(phase2.__file__).resolve(), Path(geometry.__file__).resolve(),
                       ROOT/'scripts/phase2_membrane_reference.py', ROOT/'examples/phase2_membrane_pressure.rs',
                       PROTOCOL, args.protocol, args.binary, ROOT/'Cargo.lock',
                       BASE/'full-popc-source/popc-pairs-normalized.prmtop', BASE/'walp-assembly-1/walp23-popc.prmtop',
                       BASE/'walp-assembly-1/mapping.json',
                       ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb',
                       Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml']
        for kind in ('popc', 'walp'):
            prep = BASE/('full-popc-continuous-9' if kind == 'popc' else 'walp-refine-5')
            early_files.extend([prep/'manifest.json', prep/'stage-2.inpcrd'])
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            early_files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
        early_pins = phase2.snapshot_sources(list(dict.fromkeys(early_files)), args.output)
        phase2.write_json(args.output/'queue-source-lock.json', {'source_sha256': early_pins})
        start = time.monotonic()
        record_queue_state(args.output, 'queued', gate=protocol['resource']['start_gate'])
        while True:
            heating = [directory/'manifest.json' for directory in heating_dirs]
            native = ([args.after_native/f'{dt}fs-{i}'/'capture-process.json' for dt in (1, 2) for i in (1, 2, 3)]
                      if args.after_native else [args.after_recovery_ensemble/'manifest.json'])
            if any(p.exists() and phase2.load_json(p.read_text())['status'] != 'passed_bounded_heating_checks' for p in heating):
                raise ValueError('heating prerequisite has not passed')
            if args.after_recovery_ensemble and native[0].exists() and not recovery_ensemble_completed(phase2.load_json(native[0].read_text())):
                raise ValueError('recovery ensemble prerequisite did not complete successfully')
            if all(p.exists() for p in heating+native):
                if args.after_native:
                    if any(phase2.load_json(p.read_text())['exit_code'] != 0 for p in native):
                        raise ValueError('native water prerequisite did not complete successfully')
                break
            if time.monotonic()-start > protocol['resource']['queue_wall_limit_seconds']:
                raise TimeoutError('resource queue limit exceeded')
            time.sleep(10)
        report['queue_seconds'] = time.monotonic()-start
        if any(phase2.sha(path) != digest for path, digest in early_pins.items()):
            raise ValueError('queued pressure sources or ingredients changed')
        record_queue_state(args.output, 'running', queue_seconds=report['queue_seconds'])
        import openmm as mm
        report['reference_versions'] = {'openmm': mm.version.version, 'numpy': np.__version__, 'platform': 'Reference'}
        files = [Path(__file__).resolve(), Path(phase2.__file__).resolve(), Path(geometry.__file__).resolve(),
                 ROOT/'scripts/phase2_membrane_reference.py', ROOT/'examples/phase2_membrane_pressure.rs',
                 PROTOCOL, args.protocol, args.binary, ROOT/'gumol-sim/src/md/molecular_scaling.rs',
                 ROOT/'gumol-sim/src/md/synchronized_experimental.rs', *heating, *native]
        # Pin all producer sources and physical ingredients after the queue gate.
        for kind in ('popc', 'walp'):
            prep = BASE/('full-popc-continuous-9' if kind == 'popc' else 'walp-refine-5')
            files.extend([prep/'manifest.json', prep/'stage-2.inpcrd', heating_dirs[('popc', 'walp').index(kind)]/'state-2000.json'])
        files.extend([BASE/'full-popc-source/popc-pairs-normalized.prmtop', BASE/'walp-assembly-1/walp23-popc.prmtop',
                      BASE/'walp-assembly-1/mapping.json', ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb'])
        files.extend([ROOT/'Cargo.lock', Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml'])
        for kind, heating_path in zip(('popc', 'walp'), heating):
            h = phase2.load_json(heating_path.read_text())
            top = BASE/('full-popc-source/popc-pairs-normalized.prmtop' if kind == 'popc' else 'walp-assembly-1/walp23-popc.prmtop')
            coords = BASE/('full-popc-continuous-9' if kind == 'popc' else 'walp-refine-5')/'stage-2.inpcrd'
            if any(h['input_sha256'].get(str(p)) != phase2.sha(p) for p in (top, coords)):
                raise ValueError('pressure inputs differ from the checked heating inputs')
            frame = heating_path.parent/'state-2000.json'
            if h['output_sha256'].get(frame.name) != phase2.sha(frame):
                raise ValueError('final heating frame bytes changed')
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
        pins = phase2.snapshot_sources(list(dict.fromkeys(files)), args.output)
        report['input_sha256'] = pins
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')

        def run(command, directory, limit):
            directory.mkdir()
            began = time.monotonic()
            with (directory/'stdout').open('x') as out, (directory/'stderr').open('x') as err:
                def memory_limit():
                    resource.setrlimit(resource.RLIMIT_AS, (protocol['resource']['address_limit_bytes'],)*2)
                child = subprocess.Popen(command, env=env, stdout=out, stderr=err, preexec_fn=memory_limit)
                while True:
                    pid, status, usage = os.wait4(child.pid, os.WNOHANG)
                    if pid:
                        break
                    if time.monotonic()-began > limit:
                        child.kill()
                        _, status, usage = os.wait4(child.pid, 0)
                        break
                    time.sleep(.1)
            child.returncode = os.waitstatus_to_exitcode(status)
            result = {'exit_code': child.returncode, 'wall_seconds': time.monotonic()-began, 'peak_rss_kib': usage.ru_maxrss}
            phase2.write_json(directory/'process.json', result)
            if child.returncode:
                raise ValueError(f'{directory.name} calculation failed; retained stderr has details')
            return phase2.load_json((directory/'stdout').read_text())

        for kind, heating_dir in zip(('popc', 'walp'), heating_dirs):
            top = BASE/('full-popc-source/popc-pairs-normalized.prmtop' if kind == 'popc' else 'walp-assembly-1/walp23-popc.prmtop')
            coords = BASE/('full-popc-continuous-9' if kind == 'popc' else 'walp-refine-5')/'stage-2.inpcrd'
            for state in ('minimized', 'heated'):
                directory = args.output/(kind+'-'+state)
                directory.mkdir()
                case = {'kind': kind, 'state': state, 'status': 'failed'}
                report['cases'].append(case)
                command = [str(args.binary), str(top), str(coords)]
                if state == 'heated':
                    command.append(str(heating_dir/'state-2000.json'))
                capture = run(command, directory/'native', protocol['resource']['wall_limit_seconds_per_native'])
                phase2.write_json(directory/'capture.json', capture)
                refs = {}
                for level in ('coarse', 'fine'):
                    gate_option = '--after-native' if args.after_native else '--after-recovery-ensemble'
                    gate_path = args.after_native if args.after_native else args.after_recovery_ensemble
                    command = [sys.executable, str(Path(__file__).resolve()), '--output', str(directory/level), '--worker', level,
                               '--kind', kind, '--capture', str(directory/'capture.json'), gate_option, str(gate_path),
                               '--protocol', str(args.protocol)]
                    refs[level] = run(command, directory/level, protocol['resource']['wall_limit_seconds_per_reference'])
                coarse = np.load(directory/'coarse/forces.npy')
                fine = np.load(directory/'fine/forces.npy')
                actual = np.asarray(capture['forces_kj_mol_nm'])
                case['native_force_failures'] = int(np.sum(np.abs(actual-fine) > .01+1e-4*np.abs(fine)))
                case['reference_force_convergence_failures'] = int(np.sum(np.abs(coarse-fine) > .001+1e-5*np.abs(fine)))
                axes = []
                for axis in range(3):
                    a, b = (refs[level]['axes'][axis]['estimates'] for level in ('coarse', 'fine'))
                    expected = b[-1]['pressure_bar']
                    error = abs(capture['pressure_bar'][axis]-expected)
                    limit = .1+1e-4*abs(expected)
                    convergence = .05+5e-5*abs(expected)
                    strain_error = abs(b[0]['pressure_bar']-expected)
                    mesh_error = max(abs(x['pressure_bar']-y['pressure_bar']) for x, y in zip(a, b))
                    axes.append({'axis': axis, 'native_bar': capture['pressure_bar'][axis], 'reference_bar': expected,
                                 'error_bar': error, 'limit_bar': limit, 'strain_convergence_error_bar': strain_error,
                                 'mesh_convergence_error_bar': mesh_error, 'convergence_limit_bar': convergence,
                                 'passed': error <= limit and strain_error <= convergence and mesh_error <= convergence})
                case['axes'] = axes
                case['geometry_passed'] = max(capture['initial_geometry_error'], capture['post_step_geometry_error']) <= 1e-4
                passed = case['geometry_passed'] and case['native_force_failures'] == 0 and case['reference_force_convergence_failures'] == 0 and all(a['passed'] for a in axes)
                case['status'] = 'passed_saved_state_pressure_checks' if passed else 'unresolved_pressure_or_numerical_screens'
                case['output_sha256'] = {str(p.relative_to(directory)): phase2.sha(p) for p in directory.rglob('*') if p.is_file()}
                phase2.write_json(directory/'result.json', case)
                print(json.dumps({'kind': kind, 'state': state, 'status': case['status'], 'axes': axes}), flush=True)
        if any(phase2.sha(Path(p)) != digest for p, digest in pins.items()):
            raise ValueError('pressure comparison sources changed')
        report['status'] = 'passed_saved_state_pressure_checks' if all(c['status'] == 'passed_saved_state_pressure_checks' for c in report['cases']) else 'unresolved_pressure_or_numerical_screens'
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(args.output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure')}, allow_nan=False))
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
