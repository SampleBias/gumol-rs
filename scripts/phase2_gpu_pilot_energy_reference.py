#!/usr/bin/env python3
"""Compare saved pilot geometries with independent OpenMM reference energies.

This evaluates the shared Gumol energy, not a GPU-computed energy. The two
independent PME grids provide a convergence screen for the reference itself.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys


GRIDS = ((336, 336, 420), (384, 384, 480))


def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            value.update(chunk)
    return value.hexdigest()


def compare(native, coarse, fine):
    if any(isinstance(x, bool) or not isinstance(x, (float, int)) or not math.isfinite(x)
           for x in (native, coarse, fine)):
        raise ValueError('non-finite energy')
    error = abs(native - fine)
    limit = 0.01 + 1e-5 * abs(fine)
    convergence_error = abs(coarse - fine)
    convergence_limit = 0.001 + 1e-6 * abs(fine)
    return {'native_kj_mol': native, 'reference_coarse_kj_mol': coarse,
            'reference_fine_kj_mol': fine, 'error_kj_mol': error, 'limit_kj_mol': limit,
            'convergence_error_kj_mol': convergence_error,
            'convergence_limit_kj_mol': convergence_limit,
            'passed': error <= limit and convergence_error <= convergence_limit}


def load_frame(path, expected_step, final=False):
    with path.open() as stream:
        frames = [json.loads(line) for line in stream]
    frame = frames[-1] if final else frames[0]
    if frame.get('step') != expected_step:
        raise ValueError('incorrect reference geometry step')
    return frame


def evaluate(topology, frames, grid):
    import numpy as np
    import openmm as mm
    from openmm import app, unit

    source = app.AmberPrmtopFile(str(topology))
    system = source.createSystem(nonbondedMethod=app.NoCutoff, constraints=None,
                                 rigidWater=False, removeCMMotion=False)
    if system.getNumParticles() != 32512:
        raise ValueError('reference topology atom count differs')
    nonbonded = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    if len(nonbonded) != 1:
        raise ValueError('reference topology nonbonded terms differ')
    force = nonbonded[0]
    force.setNonbondedMethod(mm.NonbondedForce.PME)
    force.setCutoffDistance(1.0 * unit.nanometer)
    force.setPMEParameters(4.5 / unit.nanometer, *grid)
    force.setUseDispersionCorrection(True)
    force.setUseSwitchingFunction(False)
    force.setExceptionsUsePeriodicBoundaryConditions(True)
    # A valid periodic box must exist before constructing a PME context.
    system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i] * 10)) * unit.nanometer
                                          for i in range(3)))
    integrator = mm.VerletIntegrator(0.001 * unit.picosecond)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    energies = []
    for frame in frames:
        positions = np.asarray(frame['positions_nm'], dtype=float)
        cell = np.asarray(frame['box_nm'], dtype=float)
        if (positions.shape != (32512, 3) or cell.shape != (3,)
                or not np.isfinite(positions).all() or not np.isfinite(cell).all()
                or np.min(cell) <= 2.0):
            raise ValueError('invalid reference geometry')
        context.setPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i] * cell[i])) * unit.nanometer
                                        for i in range(3)))
        context.setPositions(positions * unit.nanometer)
        energy = context.getState(getEnergy=True).getPotentialEnergy()
        energies.append(energy.value_in_unit(unit.kilojoule_per_mole))
    return energies


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--topology', type=Path, required=True)
    parser.add_argument('--pilot', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    inputs = [args.topology, *(args.pilot / name for name in
              ('frames-1.jsonl', 'frames-2.jsonl', 'backend-initial.json', 'backend-final.json'))]
    pins = {str(path): digest(path) for path in inputs}
    report = {'schema_version': 1, 'status': 'failed_or_incomplete', 'inputs_sha256': pins,
              'platform': 'OpenMM Reference', 'pme_alpha_per_nm': 4.5, 'grids': GRIDS,
              'limitations': 'The tested Gumol energy is shared CPU energy, not GPU energy.'}
    try:
        import openmm
        report['openmm_version'] = openmm.__version__
        frames = [load_frame(inputs[1], 0), load_frame(inputs[2], 1000, final=True)]
        captures = [json.loads(path.read_text()) for path in inputs[3:]]
        if [capture.get('step') for capture in captures] != [0, 1000]:
            raise ValueError('energy capture step differs')
        coarse = evaluate(args.topology, frames, GRIDS[0])
        fine = evaluate(args.topology, frames, GRIDS[1])
        report['comparisons'] = [dict(step=step, **compare(capture['shared_energy_kj_mol'], c, f))
                                 for step, capture, c, f in zip((0, 1000), captures, coarse, fine)]
        if any(digest(path) != pins[str(path)] for path in inputs):
            raise ValueError('reference input changed during comparison')
        report['status'] = ('independent_energy_checks_passed'
                            if all(row['passed'] for row in report['comparisons'])
                            else 'unresolved_energy_checks')
    except Exception as error:
        report['failure'] = f'{type(error).__name__}: {error}'
    with args.output.open('x') as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}))
    return int(report['status'] != 'independent_energy_checks_passed')


if __name__ == '__main__':
    sys.exit(main())
