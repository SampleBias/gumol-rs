#!/usr/bin/env python3
"""Compare raw and tangent-projected forces in a bounded cleanup diagnostic."""
import json
import gc
from pathlib import Path
import resource
import sys
import time

import numpy as np
import openmm as mm
from openmm import app, unit
import parmed

import rigid_water_constraints as rigid
import validate_popc_source_gromacs as bounded

ROOT, GATE = bounded.ROOT, bounded.GATE
TOP = ROOT/'dev_archive/generated/walp23-popc-exception-repair-20261108/walp23-popc.prmtop'
ORIGINAL = ROOT/'dev_archive/generated/walp23-popc-exception-repair-20261108/walp23-popc.inpcrd'
INPUT = ROOT/'dev_archive/generated/walp23-popc-preparation-longer-followup-20261108/candidate.inpcrd'
FAIL = GATE/'walp23-popc-rigid-longer-followup-20261109.json'
AUDIT = GATE/'rigid-water-audit-serialization-followup-20261109.json'
PRIOR = GATE/'walp23-rigid-force-diagnostic-20261109.json'
PROTOCOL = GATE/'WALP23_RIGID_DIAGNOSTIC_CHECKPOINT_PROTOCOL.md'
OUT = ROOT/'dev_archive/generated/walp23-rigid-diagnostic-checkpoint-20261109'
REPORT = GATE/'walp23-rigid-diagnostic-checkpoint-20261109.json'


def child():
    top = app.AmberPrmtopFile(str(TOP))
    start = app.AmberInpcrdFile(str(INPUT))
    anchor = app.AmberInpcrdFile(str(ORIGINAL))
    system = top.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1*unit.nanometer,
                              constraints=app.HBonds, rigidWater=True, ewaldErrorTolerance=1e-6,
                              removeCMMotion=False)
    info, _ = rigid.ensure_rigid_water(system, top.topology)
    if info != {'waters': 5109, 'added_hh_constraints': 5109, 'total_constraints': 24867}:
        raise ValueError('unexpected constraint model')
    next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce)).setUseDispersionCorrection(False)
    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles())])
    if np.min(masses) <= 0 or not np.isfinite(masses).all():
        raise ValueError('invalid masses')
    initial = np.asarray(anchor.positions.value_in_unit(unit.nanometer))
    restraint = mm.CustomExternalForce('0.5*k*periodicdistance(x,y,z,x0,y0,z0)^2')
    restraint.addGlobalParameter('k', 1000.)
    for name in ('x0', 'y0', 'z0'):
        restraint.addPerParticleParameter(name)
    for i in range(373):
        if masses[i] > 2:
            restraint.addParticle(i, initial[i].tolist())
    system.addForce(restraint)
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('CPU'), {'Threads': '1'})
    context.setPositions(start.positions)
    context.applyConstraints(1e-8)
    before = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    tick = time.monotonic()
    mm.LocalEnergyMinimizer.minimize(context, 10*unit.kilojoule_per_mole/unit.nanometer, 25)
    elapsed = time.monotonic()-tick
    state = context.getState(getEnergy=True, getForces=True, getPositions=True)
    after = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
    xyz = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
    box = np.diag(np.asarray(start.boxVectors.value_in_unit(unit.angstrom)))
    constraint_error = 0.
    for i in range(system.getNumConstraints()):
        a, b, target = system.getConstraintParameters(i)
        delta = xyz[a]-xyz[b]
        delta -= box*np.rint(delta/box)
        constraint_error = max(constraint_error, abs(np.linalg.norm(delta)/target.value_in_unit(unit.angstrom)-1))
    context.setVelocities((forces/masses[:, None])*unit.nanometer/unit.picosecond)
    context.applyVelocityConstraints(1e-8)
    projected = np.asarray(context.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(
        unit.nanometer/unit.picosecond))*masses[:, None]
    if (not np.isfinite(forces).all() or not np.isfinite(projected).all() or not np.isfinite(xyz).all() or
            not np.isfinite(before) or not np.isfinite(after) or after >= before or constraint_error > 1e-4):
        raise ValueError('nonfinite force or non-decreasing energy')
    atoms = list(top.topology.atoms())
    def stats(array):
        lengths = np.linalg.norm(array, axis=1)
        i = int(np.argmax(lengths))
        atom = atoms[i]
        return {'max_kj_mol_nm': float(lengths[i]), 'rms_components_kj_mol_nm': float(np.sqrt(np.mean(array**2))),
                'atom_index_zero_based': i, 'atom_name': atom.name, 'residue_name': atom.residue.name}
    result = {'energy_before_kj_mol': float(before), 'energy_after_kj_mol': float(after),
              'raw': stats(forces), 'tangent_projected': stats(projected), 'constraints': info,
              'maximum_relative_constraint_error': constraint_error, 'minimization_seconds': elapsed}
    del context, integrator, system, top, restraint
    gc.collect()
    structure = parmed.load_file(str(TOP), xyz=str(ORIGINAL))
    structure.coordinates = xyz
    structure.save(str(OUT/'diagnostic-only.inpcrd'))
    print(json.dumps(result, allow_nan=False))


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite diagnostic')
    if (json.loads(FAIL.read_text())['status'] != 'failed' or json.loads(AUDIT.read_text())['status'] != 'passed' or
            json.loads(PRIOR.read_text())['status'] != 'passed'):
        raise ValueError('missing failed cleanup or constraint audit')
    OUT.mkdir(parents=True)
    paths = [Path(__file__).resolve(), Path(rigid.__file__).resolve(), TOP, ORIGINAL, INPUT, FAIL, AUDIT, PRIOR, PROTOCOL]
    pins = {str(p): bounded.sha(p) for p in paths}
    result = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins}
    try:
        def limit():
            resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))
        bounded.limit = limit
        run = bounded.run([sys.executable, str(Path(__file__).resolve()), 'child'], OUT, 'diagnostic')
        result['run'] = run
        if run['exit_code'] != 0 or run['timed_out']:
            raise ValueError(f'diagnostic failed: {(OUT/"diagnostic.stderr").read_text()[-1500:]}')
        result['measurements'] = json.loads((OUT/'diagnostic.stdout').read_text())
        result['restart_sha256'] = bounded.sha(OUT/'diagnostic-only.inpcrd')
        if any(bounded.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during diagnostic')
        result['status'] = 'passed'
    except Exception as error:
        result['failure'] = str(error)
    REPORT.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: result.get(k) for k in ('status', 'failure', 'measurements', 'run')}))
    if result['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    child() if sys.argv[1:] == ['child'] else main()
