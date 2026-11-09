#!/usr/bin/env python3
"""Compare post-constraint cropped POPC energies/forces with OpenMM Reference."""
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

import validate_ewald_charge_virial as base
import validate_pme_amber_popc_reference as bounded

ROOT, GATE = base.ROOT, base.GATE
PROTOCOL = GATE/'POPC_POSTCONSTRAINT_REFERENCE_PROTOCOL.md'
REPORT = GATE/'popc-postconstraint-reference.json'
PRIOR = GATE/'pme-amber-popc-reference.json'
COMPAT = GATE/'popc-molecular-compatibility.json'
EXAMPLE = ROOT/'examples/phase2_popc_postconstraint_reference.rs'
BINARY = Path('/tmp/gumol-phase2-clean-cli-20261108/release/examples/phase2_popc_postconstraint_reference')
ARCHIVE = ROOT/'dev_archive/generated/ewald-revised-rule-20261108/gumol-ewald-unseen-states-20261108'
SEEDS = (13061, 13079, 13093)


def compare(energy, forces, expected_energy, expected_forces):
    forces, expected_forces = np.asarray(forces, dtype=float), np.asarray(expected_forces, dtype=float)
    if forces.shape != (8273, 3) or expected_forces.shape != forces.shape or not np.isfinite(forces).all() or not np.isfinite(expected_forces).all():
        raise ValueError('invalid force arrays')
    if not math.isfinite(energy) or not math.isfinite(expected_energy):
        raise ValueError('nonfinite energy')
    eerror = abs(energy-expected_energy)
    elimit = .01+1e-5*abs(expected_energy)
    difference = np.abs(forces-expected_forces)
    limits = .01+1e-4*np.abs(expected_forces)
    index = np.unravel_index(np.argmax(difference), difference.shape)
    failures = int(np.count_nonzero(difference > limits))
    return {'energy_error_kj_mol': eerror, 'energy_limit_kj_mol': elimit,
            'max_force_error_kj_mol_nm': float(difference[index]),
            'max_force_error_atom': int(index[0]), 'max_force_error_axis': int(index[1]),
            'force_components_over_limit': failures,
            'rms_force_error_kj_mol_nm': float(np.sqrt(np.mean(difference*difference))),
            'passed': bool(eerror <= elimit and failures == 0)}


def worker(top, state_path, accuracy):
    data = json.loads(state_path.read_text())
    positions = np.asarray(data['positions_nm'], dtype=float)
    lengths = np.asarray(data['initial_cell_nm'], dtype=float)
    if positions.shape != (8273, 3) or lengths.shape != (3,) or not np.isfinite(positions).all() or not np.isfinite(lengths).all() or np.min(lengths) <= 2.:
        raise ValueError('invalid post-setup reference state')
    system = app.AmberPrmtopFile(str(top)).createSystem(nonbondedMethod=app.Ewald,
        nonbondedCutoff=1*unit.nanometer, constraints=None, rigidWater=False, ewaldErrorTolerance=accuracy)
    system.setDefaultPeriodicBoxVectors(mm.Vec3(lengths[0], 0., 0.), mm.Vec3(0., lengths[1], 0.), mm.Vec3(0., 0., lengths[2]))
    force = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    force.setUseDispersionCorrection(False)
    force.setExceptionsUsePeriodicBoundaryConditions(True)
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    context.setPositions(positions*unit.nanometer)
    state = context.getState(getEnergy=True, getForces=True)
    energy = float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
    forces = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
    if not math.isfinite(energy) or not np.isfinite(forces).all():
        raise ValueError('nonfinite OpenMM reference')
    print(json.dumps({'energy_kj_mol': energy, 'forces_kj_mol_nm': forces.tolist(),
                      'openmm_version': mm.version.version}, allow_nan=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker', action='store_true')
    parser.add_argument('--top', type=Path)
    parser.add_argument('--state', type=Path)
    parser.add_argument('--accuracy', type=float)
    args = parser.parse_args()
    if args.worker:
        worker(args.top, args.state, args.accuracy)
        return
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    previous = json.loads(PRIOR.read_text())
    if previous['status'] != 'passed' or json.loads(COMPAT.read_text())['status'] != 'passed':
        raise ValueError('expected prior reference and compatibility checks')
    files = [PROTOCOL, PRIOR, COMPAT, Path(__file__).resolve(), Path(bounded.__file__).resolve(),
             EXAMPLE, BINARY, ROOT/'Cargo.lock', Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve()]
    for seed in SEEDS:
        for name in ('popc-smoke.prmtop', 'popc-smoke.inpcrd'):
            path = ARCHIVE/str(seed)/name
            if previous['input_sha256'].get(str(path)) != base.sha(path):
                raise ValueError(f'fixture identity differs for seed {seed}')
            files.append(path)
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        files += sorted((ROOT/crate/'src').rglob('*.rs'))
    pins = {str(path): base.sha(path) for path in files}
    report = {'schema_version': 1, 'kind': 'popc-postconstraint-reference', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version, 'numpy_version': np.__version__,
              'limits': {'wall_seconds_per_calculation': 120, 'address_space_bytes': 2*1024**3},
              'cases': [], 'failure': None,
              'limitations': 'Three related cropped states, shared Amber topology, static energy/forces only; no virial, membrane or production validation.'}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    bounded.TIMEOUT = 120
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-popc-postconstraint-') as name:
            directory = Path(name)
            for seed in SEEDS:
                case = {'seed': seed, 'failure': None}
                report['cases'].append(case)
                try:
                    top = ARCHIVE/str(seed)/'popc-smoke.prmtop'
                    crd = ARCHIVE/str(seed)/'popc-smoke.inpcrd'
                    state, stderr = directory/f'{seed}-gumol.json', directory/f'{seed}-gumol.err'
                    run = bounded.bounded([str(BINARY), str(top), str(crd)], state, stderr, env)
                    case['gumol_run'] = run
                    case['gumol_stderr'] = stderr.read_text(errors='replace')[-4000:]
                    if run['exit_code'] != 0 or run['timed_out']:
                        raise ValueError('Gumol calculation failed or timed out')
                    data = json.loads(state.read_text())
                    if data.get('atoms') != 8273 or data.get('constraints', 0) <= 0 or data.get('completed_steps') != 1:
                        raise ValueError('incomplete Gumol output')
                    refs = []
                    for accuracy in (1e-9, 1e-10):
                        output, referr = directory/f'{seed}-{accuracy}.json', directory/f'{seed}-{accuracy}.err'
                        command = [sys.executable, str(Path(__file__).resolve()), '--worker', '--top', str(top),
                                   '--state', str(state), '--accuracy', str(accuracy)]
                        ref_run = bounded.bounded(command, output, referr, env)
                        if ref_run['exit_code'] != 0 or ref_run['timed_out']:
                            raise ValueError(f'OpenMM {accuracy} failed: {referr.read_text(errors="replace")[-2000:]}')
                        value = json.loads(output.read_text())
                        refs.append(value)
                        case[f'reference_{accuracy}_run'] = ref_run
                    case['reference_convergence'] = compare(refs[0]['energy_kj_mol'], refs[0]['forces_kj_mol_nm'],
                                                             refs[1]['energy_kj_mol'], refs[1]['forces_kj_mol_nm'])
                    case['comparison'] = compare(data['initial_energy_kj_mol'], data['forces_kj_mol_nm'],
                                                 refs[1]['energy_kj_mol'], refs[1]['forces_kj_mol_nm'])
                    case['gumol_energy_kj_mol'] = data['initial_energy_kj_mol']
                    case['reference_energy_kj_mol'] = refs[1]['energy_kj_mol']
                    case['constraints'] = data['constraints']
                    case['molecules'] = data['molecules']
                    case['passed'] = bool(case['reference_convergence']['passed'] and case['comparison']['passed'])
                except Exception as exc:
                    case['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
                    case['passed'] = False
                print(json.dumps({'seed': seed, 'passed': case['passed'], 'failure': case['failure'],
                                  'comparison': case.get('comparison')}), flush=True)
        if any(base.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input or executable changed during comparison')
        report['status'] = 'passed' if len(report['cases']) == 3 and all(c['passed'] for c in report['cases']) else 'failed'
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
