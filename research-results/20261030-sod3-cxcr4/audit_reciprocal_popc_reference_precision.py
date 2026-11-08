#!/usr/bin/env python3
"""Post-hoc precision audit of a static POPC reference; preserve original failure."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import openmm as mm
from openmm import app, unit

from validate_ewald_axis_permutations import within

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def worker(fixture, platform, accuracy, output):
    system = app.AmberPrmtopFile(str(fixture / 'popc-smoke.prmtop')).createSystem(
        nonbondedMethod=app.Ewald, nonbondedCutoff=1 * unit.nanometer,
        constraints=None, rigidWater=False, ewaldErrorTolerance=accuracy)
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nb.setUseDispersionCorrection(False)
    nb.setExceptionsUsePeriodicBoundaryConditions(True)
    integrator = mm.VerletIntegrator(0.001 * unit.picoseconds)
    plat = mm.Platform.getPlatformByName(platform)
    props = {'Threads': '1'} if platform == 'CPU' else {}
    context = mm.Context(system, integrator, plat, props)
    context.setPositions(app.AmberInpcrdFile(str(fixture / 'popc-smoke.inpcrd')).positions)
    state = context.getState(getEnergy=True, getForces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer))
    if not np.isfinite(energy) or not np.all(np.isfinite(forces)):
        raise ValueError('nonfinite reference')
    np.savetxt(output, forces, fmt='%.17g')
    print(json.dumps({'energy': energy, 'forces_sha256': sha(output), 'version': mm.version.version}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker', action='store_true')
    for name in ('fixture', 'output'):
        parser.add_argument('--' + name, required=True, type=Path)
    for name in ('control', 'control-dir', 'work-dir'):
        parser.add_argument('--' + name, type=Path)
    parser.add_argument('--platform')
    parser.add_argument('--accuracy', type=float)
    args = parser.parse_args()
    if args.worker:
        worker(args.fixture, args.platform, args.accuracy, args.output)
        return
    if args.work_dir is None or args.control is None or args.control_dir is None:
        parser.error('control, control-dir and work-dir required')
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new paths')
    control = json.loads(args.control.read_text())
    top, crd = (args.fixture / name for name in ('popc-smoke.prmtop', 'popc-smoke.inpcrd'))
    for p in (top, crd):
        if control['input_sha256'].get(str(p)) != sha(p):
            raise ValueError('fixture differs from control')
    prior_forces = args.control_dir / 'openmm-forces.txt'
    if sha(prior_forces) != control['reference_forces_sha256']:
        raise ValueError('reference forces differ from control')
    candidates = []
    for case in control['cases']:
        path = args.control_dir / ('candidate-' + str(case['accuracy']) + '.txt')
        if sha(path) != case['stdout_sha256']:
            raise ValueError('candidate forces differ from control')
        with path.open() as f:
            label, value = f.readline().split()
            if label != 'energy_kj_mol':
                raise ValueError('bad snapshot')
            candidates.append((case['accuracy'], float(value), np.loadtxt(f), path))
    old_forces = np.loadtxt(prior_forces)
    pins = {str(p): sha(p) for p in [args.control, top, crd, prior_forces, Path(__file__).resolve(),
            GATE / 'RECIPROCAL_RULE_POPC_PRECISION_PROTOCOL.md'] + [x[3] for x in candidates]}
    args.work_dir.mkdir(parents=True)
    results = []
    for platform, accuracy in (('CPU', 1e-10), ('Reference', 1e-9)):
        output = args.work_dir / (platform + '-forces.txt')
        command = [sys.executable, str(Path(__file__).resolve()), '--worker', '--fixture', str(args.fixture.resolve()),
                   '--output', str(output.resolve()), '--platform', platform, '--accuracy', str(accuracy)]
        start = time.monotonic()
        try:
            proc = subprocess.run(command, env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'),
                                  capture_output=True, text=True, timeout=180)
            item = {'platform': platform, 'tolerance': accuracy, 'seconds': time.monotonic()-start,
                    'exit_code': proc.returncode}
            if proc.returncode:
                item['failure'] = proc.stderr[-2000:]
            else:
                meta = json.loads(proc.stdout)
                new_forces = np.loadtxt(output)
                if new_forces.shape != old_forces.shape or sha(output) != meta['forces_sha256']:
                    raise ValueError('bad worker output')
                item['reference'] = meta
                item['original_cpu_vs_new'] = within(control['reference_energy_kj_mol'], old_forces,
                                                      meta['energy'], new_forces)
                item['candidate_vs_new'] = []
                for acc, energy, forces, _ in candidates:
                    comparison = within(energy, forces, meta['energy'], new_forces)
                    comparison['force_components_over_limit'] = int(np.count_nonzero(
                        np.abs(forces-new_forces) > 0.01+1e-4*np.abs(new_forces)))
                    item['candidate_vs_new'].append({'accuracy': acc, **comparison})
        except subprocess.TimeoutExpired:
            item = {'platform': platform, 'tolerance': accuracy, 'failure': 'reference exceeded 180 seconds'}
        results.append(item)
    if any(sha(Path(path)) != value for path, value in pins.items()):
        raise ValueError('inputs changed')
    report = {'schema_version': 1, 'kind': 'posthoc-static-popc-reference-precision',
              'input_sha256': pins, 'results': results,
              'limitations': 'Follow-up only; prior failed control remains failed. No pressure or dynamics validation.'}
    with args.output.open('x') as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write('\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
