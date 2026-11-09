#!/usr/bin/env python3
"""Compare corrected POPC molecular pressure at two Ewald accuracies."""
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

import fullstep_pressure_reference as prior
import validate_ewald_charge_virial as base
import validate_ewald_lj_baseline_correction as correction
import validate_pme_amber_popc_reference as bounded
import validate_popc_baseline_cutoff_pressure as optimized
import validate_popc_molecular_pressure as reference

ROOT, GATE = base.ROOT, base.GATE
PROTOCOL = GATE/'POPC_PRESSURE_EWALD_CONVERGENCE_PROTOCOL.md'
REPORT = GATE/'popc-pressure-ewald-convergence.json'
PREVIOUS = GATE/'popc-baseline-cutoff-pressure.json'
STRAIN = 5e-6
ACCURACIES = (1e-9, 1e-10)


def pair_energy(distance, qi, qj, si, sj, ei, ej, accuracy):
    if distance <= 0 or not math.isfinite(distance) or min(ei, ej) < 0 or not 0 < accuracy < .5:
        raise ValueError('invalid pair input')
    sigma, epsilon = .5*(si+sj), math.sqrt(ei*ej)
    ratio6 = (sigma/distance)**6
    alpha = math.sqrt(-math.log(2*accuracy))
    return (4*epsilon*(ratio6*ratio6-ratio6)
            + correction.COULOMB*qi*qj*math.erfc(alpha*distance)/distance)


def worker(top, state_path, axis):
    data, amber, q, v, box, _, whole, centers, groups = reference.load_state(top, state_path)
    enumerated = optimized.pair_corrections(top, state_path, axis)
    fine = next(item for item in enumerated if item['strain'] == STRAIN)
    if fine['count'] <= 0:
        raise ValueError('no cutoff crossing exercised')
    volume = float(np.prod(box))
    results = []
    for accuracy in ACCURACIES:
        system = amber.createSystem(nonbondedMethod=app.Ewald, nonbondedCutoff=1*unit.nanometer,
                                    constraints=None, rigidWater=False, ewaldErrorTolerance=accuracy)
        system.setDefaultPeriodicBoxVectors(mm.Vec3(box[0], 0., 0.), mm.Vec3(0., box[1], 0.), mm.Vec3(0., 0., box[2]))
        nb = next(force for force in system.getForces() if isinstance(force, mm.NonbondedForce))
        nb.setUseDispersionCorrection(False)
        nb.setExceptionsUsePeriodicBoundaryConditions(True)
        if nb.getUseSwitchingFunction() or nb.getNumParticleParameterOffsets() or nb.getNumExceptionParameterOffsets():
            raise ValueError('unsupported nonbonded settings')
        params = [nb.getParticleParameters(i) for i in range(len(q))]
        charges = np.array([p[0].value_in_unit(unit.elementary_charge) for p in params])
        sigmas = np.array([p[1].value_in_unit(unit.nanometer) for p in params])
        epsilons = np.array([p[2].value_in_unit(unit.kilojoule_per_mole) for p in params])
        masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(len(q))])
        if (not all(np.isfinite(value).all() for value in (charges, sigmas, epsilons, masses)) or
            np.any(masses <= 0) or np.any(epsilons < 0)):
            raise ValueError('invalid reference particle parameters')
        momentum = np.zeros((data['molecules'], 3))
        group_mass = np.zeros(data['molecules'])
        np.add.at(momentum, groups, masses[:, None]*v)
        np.add.at(group_mass, groups, masses)
        kinetic = float(np.sum(momentum[:, axis]**2/group_mass))
        integrator = mm.VerletIntegrator(.001*unit.picoseconds)
        context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
        actual_groups = {tuple(sorted(group)) for group in context.getMolecules()}
        expected_groups = {tuple(np.flatnonzero(groups == group)) for group in range(data['molecules'])}
        if actual_groups != expected_groups:
            raise ValueError('reference molecule grouping differs')
        energies, volumes = [], []
        for sign in (1., -1.):
            positions, lengths = whole.copy(), box.copy()
            positions[:, axis] += sign*STRAIN*centers[:, axis]
            lengths[axis] *= 1+sign*STRAIN
            context.setPeriodicBoxVectors(mm.Vec3(lengths[0], 0., 0.)*unit.nanometer,
                mm.Vec3(0., lengths[1], 0.)*unit.nanometer,
                mm.Vec3(0., 0., lengths[2])*unit.nanometer)
            context.setPositions(positions*unit.nanometer)
            energy = float(context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
            if not math.isfinite(energy):
                raise ValueError('nonfinite strained reference energy')
            energies.append(energy)
            volumes.append(float(np.prod(lengths)))
        adjustments = []
        for pair in fine['pairs']:
            i, j = pair['atoms_zero_based']
            up = pair_energy(pair['plus_nm'], charges[i], charges[j], sigmas[i], sigmas[j], epsilons[i], epsilons[j], accuracy)
            um = pair_energy(pair['minus_nm'], charges[i], charges[j], sigmas[i], sigmas[j], epsilons[i], epsilons[j], accuracy)
            adjustments.append(correction.correct_difference(0., 0., pair['baseline_inside'], pair['plus_inside'], pair['minus_inside'], up, um))
        adjustment = math.fsum(adjustments)
        pressure = (kinetic/volume-(energies[0]-energies[1]+adjustment)/(volumes[0]-volumes[1]))*prior.CONVERSION
        if not math.isfinite(pressure):
            raise ValueError('nonfinite corrected pressure')
        results.append({'accuracy': accuracy, 'alpha_per_nm': math.sqrt(-math.log(2*accuracy)),
                        'plus_energy_kj_mol': energies[0], 'minus_energy_kj_mol': energies[1],
                        'cutoff_adjustment_kj_mol': adjustment, 'pressure_bar': pressure})
        del context, integrator, system
    return {'axis': axis, 'crossing_pairs': fine['count'], 'molecular_kinetic_kj_mol': kinetic,
            'references': results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker', action='store_true')
    parser.add_argument('--state', type=Path)
    parser.add_argument('--axis', type=int)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(worker(reference.TOP, args.state, args.axis), allow_nan=False))
        return
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    old = json.loads(PREVIOUS.read_text())
    if old['status'] != 'passed':
        raise ValueError('expected passing corrected reference')
    paths = [PROTOCOL, PREVIOUS, Path(__file__).resolve(), Path(optimized.__file__).resolve(),
             Path(reference.__file__).resolve(), Path(correction.__file__).resolve(), Path(bounded.__file__).resolve(),
             Path(prior.__file__).resolve(), Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve(),
             reference.BINARY, reference.EXAMPLE, reference.TOP, reference.CRD, ROOT/'Cargo.lock']
    for path in (reference.BINARY, reference.EXAMPLE, reference.TOP, reference.CRD):
        if old['input_sha256'].get(str(path)) != base.sha(path):
            raise ValueError(f'previous reference input differs: {path}')
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        for path in sorted((ROOT/crate/'src').rglob('*.rs')):
            if old['input_sha256'].get(str(path)) != base.sha(path):
                raise ValueError(f'previous reference source differs: {path}')
            paths.append(path)
    pins = {str(path): base.sha(path) for path in paths}
    report = {'schema_version': 1, 'kind': 'popc-pressure-ewald-convergence', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version, 'strain': STRAIN,
              'accuracies': ACCURACIES, 'limits': {'wall_seconds_per_calculation': 120, 'address_space_bytes': 2*1024**3},
              'axes': [], 'failure': None,
              'limitations': 'One cropped static state; no general convergence, membrane, GPU or ensemble validation.'}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    bounded.TIMEOUT = 120
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-popc-pressure-ewald-') as name:
            directory = Path(name)
            state, err = directory/'state.json', directory/'state.err'
            report['gumol_run'] = bounded.bounded([str(reference.BINARY), str(reference.TOP), str(reference.CRD)], state, err, env)
            if report['gumol_run']['exit_code'] != 0 or report['gumol_run']['timed_out']:
                raise ValueError(f'Gumol state failed: {err.read_text(errors="replace")[-2000:]}')
            data = json.loads(state.read_text())
            report['gumol_pressure_bar'] = data['pressure_bar']
            prior_case = next(case for case in old['cases'] if case['seed'] == 13061)
            for axis in range(3):
                output, err = directory/f'axis{axis}.json', directory/f'axis{axis}.err'
                command = [sys.executable, str(Path(__file__).resolve()), '--worker', '--axis', str(axis), '--state', str(state)]
                run = bounded.bounded(command, output, err, env)
                item = {'axis': axis, 'run': run}
                report['axes'].append(item)
                if run['exit_code'] != 0 or run['timed_out']:
                    raise ValueError(f'axis {axis} failed: {err.read_text(errors="replace")[-2000:]}')
                result = json.loads(output.read_text())
                p9, p10 = [entry['pressure_bar'] for entry in result['references']]
                convergence_error, convergence_limit = abs(p9-p10), .05+5e-5*abs(p10)
                pressure_error, pressure_limit = abs(data['pressure_bar'][axis]-p10), .1+1e-4*abs(p10)
                prior_p = prior_case['axes'][axis]['result']['estimates'][1]['pressure_bar']
                prior_error, prior_limit = abs(p10-prior_p), .1+1e-4*abs(prior_p)
                item.update(result=result, convergence_error_bar=convergence_error,
                            convergence_limit_bar=convergence_limit, pressure_error_bar=pressure_error,
                            pressure_limit_bar=pressure_limit, prior_error_bar=prior_error, prior_limit_bar=prior_limit,
                            passed=bool(convergence_error <= convergence_limit and pressure_error <= pressure_limit
                                        and prior_error <= prior_limit and result['crossing_pairs'] > 0))
                print(json.dumps({'axis': axis, 'passed': item['passed'], 'convergence_error_bar': convergence_error,
                                  'pressure_error_bar': pressure_error}), flush=True)
        if any(base.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input changed during calculation')
        report['status'] = 'passed' if len(report['axes']) == 3 and all(a['passed'] for a in report['axes']) else 'failed'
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
