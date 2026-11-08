#!/usr/bin/env python3
"""Supplemental, retrospective static POPC comparison; not membrane validation."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
import openmm as mm
from openmm import app, unit

from validate_ewald_axis_permutations import within

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('candidate', 'experiment', 'fixture', 'work-dir', 'output'):
        parser.add_argument('--' + name, required=True, type=Path)
    args = parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new paths')
    data = json.loads(args.experiment.read_text())
    if data['failure'] is not None or data['input_sha256'].get(str(args.candidate)) != sha(args.candidate):
        raise ValueError('candidate differs from synthetic experiment')
    top, crd, manifest = (args.fixture / name for name in ('popc-smoke.prmtop', 'popc-smoke.inpcrd', 'fixture.json'))
    original = json.loads(manifest.read_text())
    if sha(top) != original['topology_sha256'] or sha(crd) != original['coordinates_sha256']:
        raise ValueError('fixture differs from manifest')
    paths = [args.candidate, args.experiment, top, crd, manifest, Path(__file__).resolve(),
             GATE / 'RECIPROCAL_RULE_POPC_CONTROL_PROTOCOL.md',
             ROOT / 'research-results/20261030-sod3-cxcr4/validate_ewald_axis_permutations.py']
    pins = {str(p): sha(p) for p in paths}
    args.work_dir.mkdir(parents=True)
    started = time.monotonic()
    system = app.AmberPrmtopFile(str(top)).createSystem(
        nonbondedMethod=app.Ewald, nonbondedCutoff=1 * unit.nanometer,
        constraints=None, rigidWater=False, ewaldErrorTolerance=1e-9)
    nonbonded = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nonbonded.setUseDispersionCorrection(False)
    nonbonded.setExceptionsUsePeriodicBoundaryConditions(True)
    integrator = mm.VerletIntegrator(0.001 * unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('CPU'), {'Threads': '1'})
    context.setPositions(app.AmberInpcrdFile(str(crd)).positions)
    state = context.getState(getEnergy=True, getForces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer))
    reference_seconds = time.monotonic() - started
    np.savetxt(args.work_dir / 'openmm-forces.txt', forces, fmt='%.17g')
    cases = []
    env = dict(os.environ, RAYON_NUM_THREADS='4', OMP_NUM_THREADS='1')
    for accuracy in (1e-5, 1e-7):
        start = time.monotonic()
        try:
            proc = subprocess.run([str(args.candidate.resolve()), str(top.resolve()), str(crd.resolve()), str(accuracy)],
                                  env=env, capture_output=True, text=True, timeout=180)
            elapsed = time.monotonic() - start
            label = str(accuracy)
            (args.work_dir / ('candidate-' + label + '.txt')).write_text(proc.stdout)
            (args.work_dir / ('candidate-' + label + '.stderr')).write_text(proc.stderr)
            case = {'accuracy': accuracy, 'exit_code': proc.returncode, 'elapsed_seconds': elapsed,
                    'stdout_sha256': sha(args.work_dir / ('candidate-' + label + '.txt')),
                    'stderr_sha256': sha(args.work_dir / ('candidate-' + label + '.stderr'))}
            if proc.returncode == 0:
                with (args.work_dir / ('candidate-' + label + '.txt')).open() as f:
                    tag, value = f.readline().split()
                    if tag != 'energy_kj_mol':
                        raise ValueError('bad candidate output')
                    candidate_forces = np.loadtxt(f)
                if candidate_forces.shape != forces.shape or not np.all(np.isfinite(candidate_forces)):
                    raise ValueError('bad candidate force array')
                comparison = within(float(value), candidate_forces, energy, forces)
                comparison['force_component_rms_difference_kj_mol_nm'] = float(np.sqrt(np.mean((candidate_forces-forces)**2)))
                comparison['force_components_over_limit'] = int(np.count_nonzero(np.abs(candidate_forces-forces) > 0.01+1e-4*np.abs(forces)))
                case.update({'parameters': proc.stderr.splitlines()[0], 'comparison': comparison})
                case['passed'] = comparison['energy_passed'] and comparison['force_passed']
            else:
                case['passed'] = False
                case['stderr'] = proc.stderr[-2000:]
        except subprocess.TimeoutExpired:
            case = {'accuracy': accuracy, 'passed': False, 'failure': 'candidate exceeded 180 seconds'}
        cases.append(case)
    if any(sha(Path(p)) != h for p, h in pins.items()):
        raise ValueError('inputs changed during execution')
    report = {'schema_version': 1, 'kind': 'retrospective-static-popc-control',
              'status': 'passed' if all(c['passed'] for c in cases) else 'failed',
              'input_sha256': pins, 'openmm_version': mm.version.version,
              'reference_accuracy': 1e-9, 'reference_seconds': reference_seconds,
              'reference_energy_kj_mol': energy,
              'reference_forces_sha256': sha(args.work_dir / 'openmm-forces.txt'), 'cases': cases,
              'limitations': 'Previously used fixed fixture; no independent import, pressure, dynamics or membrane validation.'}
    with args.output.open('x') as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write('\n')
    print(json.dumps(report, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
