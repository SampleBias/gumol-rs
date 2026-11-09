#!/usr/bin/env python3
"""Compare cropped POPC molecular pressure with OpenMM energy strains."""
import argparse
import json
import math
import os
from pathlib import Path
import sys
import tempfile

import numpy as np
import openmm as mm
from openmm import app, unit

import audit_popc_molecular_strain as audit
import fullstep_pressure_reference as prior
import validate_ewald_charge_virial as base
import validate_pme_amber_popc_reference as bounded
import validate_popc_postconstraint_reference as previous

ROOT, GATE = base.ROOT, base.GATE
PROTOCOL = GATE/'POPC_MOLECULAR_PRESSURE_REFERENCE_PROTOCOL.md'
REPORT = GATE/'popc-molecular-pressure-reference.json'
STRAIN_REPORT = GATE/'popc-molecular-strain-audit.json'
EXAMPLE = ROOT/'examples/phase2_popc_molecular_pressure_reference.rs'
BINARY = Path('/tmp/gumol-phase2-clean-cli-20261108/release/examples/phase2_popc_molecular_pressure_reference')
TOP = previous.ARCHIVE/'13061/popc-smoke.prmtop'
CRD = previous.ARCHIVE/'13061/popc-smoke.inpcrd'
STRAINS = (1e-7, 5e-8)


def sided_crossings(delta, center_delta, box, axis, epsilon):
    original = delta-box*np.rint(delta/box)
    base_inside = np.linalg.norm(original, axis=1) < 1.
    counts = []
    for sign in (1., -1.):
        candidate, cell = delta.copy(), box.copy()
        candidate[:, axis] += sign*epsilon*center_delta[:, axis]
        cell[axis] *= 1+sign*epsilon
        candidate -= cell*np.rint(candidate/cell)
        counts.append((np.linalg.norm(candidate, axis=1) < 1.) != base_inside)
    return counts[0], counts[1]


def load_state(top, state_path):
    data = json.loads(state_path.read_text())
    q = np.asarray(data['positions_nm'], dtype=float)
    v = np.asarray(data['velocities_nm_ps'], dtype=float)
    box = np.asarray(data['initial_cell_nm'], dtype=float)
    pressure = np.asarray(data['pressure_bar'], dtype=float)
    if (data.get('atoms') != 8273 or data.get('constraints', 0) <= 0 or data.get('completed_steps') != 1 or
        q.shape != (8273, 3) or v.shape != q.shape or box.shape != (3,) or pressure.shape != (3,) or
        not np.isfinite(q).all() or not np.isfinite(v).all() or not np.isfinite(box).all() or
        not np.isfinite(pressure).all() or np.min(box) <= 2.):
        raise ValueError('invalid saved molecular pressure state')
    amber = app.AmberPrmtopFile(str(top))
    whole, centers, groups = audit.molecule_images(amber.topology, q, box, data['molecules'])
    return data, amber, q, v, box, pressure, whole, centers, groups


def single_sided_audit(amber, whole, centers, box):
    system = amber.createSystem(nonbondedMethod=app.Ewald, nonbondedCutoff=1*unit.nanometer,
                                constraints=None, rigidWater=False, ewaldErrorTolerance=1e-10)
    nb = next(force for force in system.getForces() if isinstance(force, mm.NonbondedForce))
    params = [nb.getParticleParameters(i) for i in range(len(whole))]
    charge = np.array([p[0].value_in_unit(unit.elementary_charge) for p in params])
    lj = np.array([p[2].value_in_unit(unit.kilojoule_per_mole) for p in params])
    if not np.isfinite(charge).all() or not np.isfinite(lj).all() or np.any(lj < 0):
        raise ValueError('invalid nonbonded parameters')
    exceptions = set()
    for k in range(nb.getNumExceptions()):
        i, j, _, _, _ = nb.getExceptionParameters(k)
        exceptions.add((min(i, j), max(i, j)))
    counts = {(epsilon, axis, sign): 0 for epsilon in STRAINS for axis in range(3) for sign in ('plus', 'minus')}
    scalar_checks = 0
    for i in range(len(whole)-1):
        raw = whole[i+1:]-whole[i]
        displacement = centers[i+1:]-centers[i]
        lattice = np.rint(raw/box)
        distance = np.linalg.norm(raw-box*lattice, axis=1)
        active = ((charge[i] != 0) & (charge[i+1:] != 0)) | ((lj[i] != 0) & (lj[i+1:] != 0))
        for axis in range(3):
            bound = STRAINS[0]*np.abs(displacement[:, axis]-lattice[:, axis]*box[axis])
            if np.max(bound) >= np.min(box)/2-1.-1e-8:
                raise ValueError('cannot certify cutoff-neighbor candidates')
            candidates = np.flatnonzero(active & (np.abs(distance-1.) <= bound+1e-12))
            if not len(candidates):
                continue
            for epsilon in STRAINS:
                plus, minus = sided_crossings(raw[candidates], displacement[candidates], box, axis, epsilon)
                for sign, flags in (('plus', plus), ('minus', minus)):
                    for offset in candidates[flags]:
                        if (i, i+1+int(offset)) not in exceptions:
                            counts[(epsilon, axis, sign)] += 1
                for offset, a, b in zip(candidates[:10], plus[:10], minus[:10]):
                    if bool(a) != bool(b) and not audit.scalar_crossing(raw[offset], displacement[offset], box, axis, epsilon):
                        raise ValueError('single-sided/scalar crossing mismatch')
                    scalar_checks += 1
    # A tangential perturbation can cross on both sides while the endpoint
    # XOR is false; ensure this audit detects that case.
    delta = np.array([[1.-1e-10, 0., 0.]])
    shift = np.array([[0., 1., 0.]])
    p, m = sided_crossings(delta, shift, np.array([3., 3., 3.]), 1, 1e-4)
    if not (bool(p[0]) and bool(m[0])):
        raise ValueError('double-crossing control failed')
    one_delta, one_shift = np.array([1., 0., 0.]), np.array([.2, 0., 0.])
    p, m = sided_crossings(one_delta[None, :], one_shift[None, :], np.array([3., 3., 3.]), 0, 1e-5)
    if (bool(p[0]) != bool(m[0])) != audit.scalar_crossing(one_delta, one_shift, np.array([3., 3., 3.]), 0, 1e-5):
        raise ValueError('synthetic scalar crossing control failed')
    scalar_checks += 1
    if scalar_checks == 0:
        raise ValueError('no scalar cutoff controls exercised')
    return {'counts': [{'strain': e, 'axis': a, 'sign': s, 'active_crossings': counts[(e, a, s)]}
                       for e in STRAINS for a in range(3) for s in ('plus', 'minus')],
            'scalar_checks': scalar_checks, 'double_crossing_control': True,
            'passed': all(value == 0 for value in counts.values())}


def reference_axis(top, state_path, axis):
    data, amber, q, v, box, _, whole, centers, groups = load_state(top, state_path)
    system = amber.createSystem(nonbondedMethod=app.Ewald, nonbondedCutoff=1*unit.nanometer,
                                constraints=None, rigidWater=False, ewaldErrorTolerance=1e-10)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(box[0], 0., 0.), mm.Vec3(0., box[1], 0.), mm.Vec3(0., 0., box[2]))
    nb = next(force for force in system.getForces() if isinstance(force, mm.NonbondedForce))
    nb.setUseDispersionCorrection(False)
    nb.setExceptionsUsePeriodicBoundaryConditions(True)
    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(len(q))])
    if not np.isfinite(masses).all() or np.any(masses <= 0):
        raise ValueError('invalid reference masses')
    momentum = np.zeros((data['molecules'], 3))
    group_mass = np.zeros(data['molecules'])
    np.add.at(momentum, groups, masses[:, None]*v)
    np.add.at(group_mass, groups, masses)
    kinetic = np.sum(momentum[:, axis]**2/group_mass)
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    ctx = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    actual_groups = {tuple(sorted(group)) for group in ctx.getMolecules()}
    expected_groups = {tuple(np.flatnonzero(groups == group)) for group in range(data['molecules'])}
    if actual_groups != expected_groups:
        raise ValueError('OpenMM force grouping differs from topology groups')
    def set_state(positions, lengths):
        ctx.setPeriodicBoxVectors(mm.Vec3(lengths[0], 0., 0.)*unit.nanometer,
                                  mm.Vec3(0., lengths[1], 0.)*unit.nanometer,
                                  mm.Vec3(0., 0., lengths[2])*unit.nanometer)
        ctx.setPositions(positions*unit.nanometer)
        value = float(ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        if not math.isfinite(value):
            raise ValueError('nonfinite reference energy')
        return value
    raw_energy = whole_energy = None
    if axis == 0:
        raw_energy = set_state(q, box)
        whole_energy = set_state(whole, box)
        if abs(raw_energy-whole_energy) > .01:
            raise ValueError(f'reconstructed image changes OpenMM energy by {abs(raw_energy-whole_energy)} kJ/mol')
    estimates = []
    for epsilon in STRAINS:
        energies, volumes = [], []
        for sign in (1., -1.):
            positions, lengths = whole.copy(), box.copy()
            positions[:, axis] += sign*epsilon*centers[:, axis]
            lengths[axis] *= 1+sign*epsilon
            energies.append(set_state(positions, lengths))
            volumes.append(float(np.prod(lengths)))
        pressure = (kinetic/np.prod(box)-(energies[0]-energies[1])/(volumes[0]-volumes[1]))*prior.CONVERSION
        estimates.append({'strain': epsilon, 'plus_energy_kj_mol': energies[0],
                          'minus_energy_kj_mol': energies[1], 'pressure_bar': float(pressure)})
    return {'axis': axis, 'raw_energy_kj_mol': raw_energy, 'whole_energy_kj_mol': whole_energy,
            'molecular_kinetic_kj_mol': float(kinetic), 'estimates': estimates}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker', choices=('cutoff', 'axis'))
    parser.add_argument('--top', type=Path)
    parser.add_argument('--state', type=Path)
    parser.add_argument('--axis', type=int)
    args = parser.parse_args()
    if args.worker:
        if args.worker == 'cutoff':
            data, amber, q, v, box, p, whole, centers, groups = load_state(args.top, args.state)
            result = single_sided_audit(amber, whole, centers, box)
        else:
            result = reference_axis(args.top, args.state, args.axis)
        print(json.dumps(result, allow_nan=False))
        return
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    old = json.loads(previous.REPORT.read_text())
    strain = json.loads(STRAIN_REPORT.read_text())
    if old['status'] != 'passed' or strain['status'] != 'completed':
        raise ValueError('required prior checks did not complete')
    seed = next(c for c in strain['cases'] if c['seed'] == 13061)
    if any(c['ordinary_active_pairs'] for c in seed['audit']['counts'] if c['strain'] == 1e-7):
        raise ValueError('seed-13061 prior crossing condition differs')
    for path in (TOP, CRD):
        if old['input_sha256'].get(str(path)) != base.sha(path):
            raise ValueError(f'fixture identity differs: {path}')
    paths = [PROTOCOL, STRAIN_REPORT, previous.REPORT, Path(__file__).resolve(), Path(audit.__file__).resolve(),
             Path(previous.__file__).resolve(), Path(bounded.__file__).resolve(), Path(prior.__file__).resolve(),
             Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve(), EXAMPLE, BINARY, TOP, CRD, ROOT/'Cargo.lock']
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        for path in sorted((ROOT/crate/'src').rglob('*.rs')):
            if old['input_sha256'].get(str(path)) != base.sha(path):
                raise ValueError(f'prior source identity differs: {path}')
            paths.append(path)
    pins = {str(path): base.sha(path) for path in paths}
    report = {'schema_version': 1, 'kind': 'popc-molecular-pressure-reference', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version, 'numpy_version': np.__version__,
              'limits': {'wall_seconds_per_calculation': 120, 'address_space_bytes': 2*1024**3},
              'axes': [], 'failure': None,
              'limitations': 'One reused cropped static state; shared topology; no membrane, GPU or production ensemble validation.'}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    bounded.TIMEOUT = 120
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-popc-molecular-pressure-') as name:
            directory = Path(name)
            state, err = directory/'state.json', directory/'state.err'
            run = bounded.bounded([str(BINARY), str(TOP), str(CRD)], state, err, env)
            report['gumol_run'] = run
            report['gumol_stderr'] = err.read_text(errors='replace')[-4000:]
            if run['exit_code'] != 0 or run['timed_out']:
                raise ValueError('Gumol calculation failed or timed out')
            data = json.loads(state.read_text())
            report['gumol_pressure_bar'] = data['pressure_bar']
            output, err = directory/'cutoff.json', directory/'cutoff.err'
            cmd = [sys.executable, str(Path(__file__).resolve()), '--worker', 'cutoff', '--top', str(TOP), '--state', str(state)]
            cutoff_run = bounded.bounded(cmd, output, err, env)
            report['cutoff_run'] = cutoff_run
            if cutoff_run['exit_code'] != 0 or cutoff_run['timed_out']:
                raise ValueError(f'cutoff audit failed: {err.read_text(errors="replace")[-2000:]}')
            report['cutoff_audit'] = json.loads(output.read_text())
            if not report['cutoff_audit']['passed']:
                raise ValueError('active pair crossed cutoff relative to unstrained state')
            print(json.dumps({'cutoff_audit_passed': True}), flush=True)
            for axis in range(3):
                output, err = directory/f'axis{axis}.json', directory/f'axis{axis}.err'
                cmd = [sys.executable, str(Path(__file__).resolve()), '--worker', 'axis', '--axis', str(axis), '--top', str(TOP), '--state', str(state)]
                axis_run = bounded.bounded(cmd, output, err, env)
                case = {'axis': axis, 'run': axis_run}
                report['axes'].append(case)
                if axis_run['exit_code'] != 0 or axis_run['timed_out']:
                    raise ValueError(f'axis {axis} reference failed: {err.read_text(errors="replace")[-2000:]}')
                result = json.loads(output.read_text())
                coarse, fine = [item['pressure_bar'] for item in result['estimates']]
                convergence_error = abs(coarse-fine)
                convergence_limit = .05+5e-5*abs(fine)
                error = abs(data['pressure_bar'][axis]-fine)
                limit = .1+1e-4*abs(fine)
                case.update(result=result, convergence_error_bar=convergence_error,
                            convergence_limit_bar=convergence_limit, pressure_error_bar=error,
                            pressure_limit_bar=limit,
                            passed=bool(convergence_error <= convergence_limit and error <= limit))
                print(json.dumps({'axis': axis, 'passed': case['passed'], 'reference_bar': fine,
                                  'gumol_bar': data['pressure_bar'][axis], 'error_bar': error,
                                  'convergence_error_bar': convergence_error}), flush=True)
        if any(base.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input or executable changed during comparison')
        report['status'] = 'passed' if len(report['axes']) == 3 and all(c['passed'] for c in report['axes']) else 'failed'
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
