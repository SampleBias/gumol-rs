#!/usr/bin/env python3
"""Bounded, fixed-cell preparation experiment for the exploratory membrane."""
import json
import gc
import resource
import os
import subprocess
from pathlib import Path
import sys
import time

import numpy as np
import openmm as mm
from openmm import app, unit
import parmed
import rigid_water_constraints as rigid

import prepare_popc_smoke_patch as geometry
import validate_popc_source_gromacs as bounded

ROOT, GATE = bounded.ROOT, bounded.GATE
SOURCE = ROOT/'dev_archive/generated/walp23-popc-exception-repair-20261108'
OUT = ROOT/'dev_archive/generated/walp23-popc-rigid-longer-followup-20261109'
REPORT = GATE/'walp23-popc-rigid-longer-followup-20261109.json'
PROTOCOL = GATE/'WALP23_POPC_PREPARATION_PROTOCOL.md'
FOLLOWUP = GATE/'WALP23_POPC_PREPARATION_MEMORY_FOLLOWUP.md'
BUDGET = GATE/'WALP23_POPC_PREPARATION_BUDGET_FOLLOWUP.md'
SECOND = GATE/'WALP23_POPC_PREPARATION_SECOND_STAGE_PROTOCOL.md'
LONGER = GATE/'WALP23_POPC_PREPARATION_LONGER_FOLLOWUP.md'
RIGID_PROTOCOL = GATE/'WALP23_POPC_RIGID_WATER_PREPARATION_PROTOCOL.md'
RIGID_LONG = GATE/'WALP23_POPC_RIGID_LONGER_FOLLOWUP.md'
RIGID_FAILED = GATE/'walp23-popc-rigid-preparation-20261109.json'
RIGID_AUDIT = GATE/'rigid-water-audit-serialization-followup-20261109.json'
STAGE1 = GATE/'walp23-popc-preparation-longer-followup.json'
RESTART_CHECK = GATE/'walp23-popc-longer-restart-check.json'
INITIAL = ROOT/'dev_archive/generated/walp23-popc-preparation-longer-followup-20261108/candidate.inpcrd'
STATIC = GATE/'walp23-popc-static-reference.json'
AUDIT = GATE/'walp23-popc-xml-bonded-audit.json'
TOP = SOURCE/'walp23-popc.prmtop'
CRD = SOURCE/'walp23-popc.inpcrd'


def child():
    prior = json.loads(STATIC.read_text())
    if prior['status'] != 'passed' or json.loads(AUDIT.read_text())['status'] != 'passed':
        raise ValueError('the prerequisite force and bonded audits did not pass')
    if json.loads(RIGID_AUDIT.read_text())['status'] != 'passed':
        raise ValueError('rigid-water constraint audit has not passed')
    stage1 = json.loads(STAGE1.read_text())
    checked = json.loads(RESTART_CHECK.read_text())
    if (stage1['status'] != 'passed' or checked['status'] != 'passed' or
            bounded.sha(INITIAL) != stage1['output_sha256'] or
            bounded.sha(INITIAL) != checked['input_sha256'][str(INITIAL)]):
        raise ValueError('the initial restart does not match the passed first stage and read-back check')
    for path in (TOP, CRD):
        if bounded.sha(path) != prior['input_sha256'][str(path)]:
            raise ValueError(f'input differs from the static reference: {path}')
    structure = parmed.load_file(str(TOP), xyz=str(CRD))
    if len(structure.atoms) != 30976 or not np.allclose(structure.box[3:], [90, 90, 90]):
        raise ValueError('unexpected atom count or non-orthogonal cell')
    owners = np.empty(len(structure.atoms), dtype=int)
    owners[:373] = 0
    cursor = 373
    for group in range(114):
        owners[cursor:cursor+134] = 1+group
        cursor += 134
    for group in range(5109):
        owners[cursor:cursor+3] = 115+group
        cursor += 3
    if cursor != len(owners) or any(owners[b.atom1.idx] != owners[b.atom2.idx] for b in structure.bonds):
        raise ValueError('molecule groups do not match the topology')
    masses = np.array([atom.mass for atom in structure.atoms])
    box = np.asarray(structure.box[:3], dtype=float)
    del structure
    gc.collect()
    restart = app.AmberInpcrdFile(str(CRD))
    top = app.AmberPrmtopFile(str(TOP))
    system = top.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1*unit.nanometer,
                              constraints=app.HBonds, rigidWater=True, ewaldErrorTolerance=1e-6,
                              removeCMMotion=False)
    water, _ = rigid.ensure_rigid_water(system, top.topology)
    if water != {'waters': 5109, 'added_hh_constraints': 5109, 'total_constraints': 24867}:
        raise ValueError(f'unexpected corrected rigid-water constraints: {water}')
    nonbonded = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nonbonded.setUseDispersionCorrection(False)
    restraint = mm.CustomExternalForce('0.5*k*periodicdistance(x,y,z,x0,y0,z0)^2')
    restraint.addGlobalParameter('k', 1000.0)
    for name in ('x0', 'y0', 'z0'):
        restraint.addPerParticleParameter(name)
    positions = np.asarray(restart.positions.value_in_unit(unit.nanometer))
    for i in range(373):
        if masses[i] > 2.0:
            restraint.addParticle(i, positions[i].tolist())
    system.addForce(restraint)
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('CPU'), {'Threads': '1'})
    context.setPositions(app.AmberInpcrdFile(str(INITIAL)).positions)
    context.applyConstraints(1e-8)
    before = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    start = time.monotonic()
    mm.LocalEnergyMinimizer.minimize(context, 10*unit.kilojoule_per_mole/unit.nanometer, 100)
    elapsed = time.monotonic()-start
    state = context.getState(getPositions=True, getEnergy=True, getForces=True)
    after = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    xyz = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
    force = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
    if not np.isfinite(before) or not np.isfinite(after) or not np.isfinite(xyz).all() or not np.isfinite(force).all():
        raise ValueError('nonfinite energy, position or force')
    constraint_error = 0.0
    for i in range(system.getNumConstraints()):
        a, b, distance = system.getConstraintParameters(i)
        delta = xyz[a]-xyz[b]
        delta -= box*np.rint(delta/box)
        actual = np.linalg.norm(delta)
        target = distance.value_in_unit(unit.angstrom)
        constraint_error = max(constraint_error, abs(actual/target-1))
    minimum, pair = geometry.minimum_heavy_distance(xyz, owners, masses, box)
    maximum_force = float(np.max(np.linalg.norm(force, axis=1)))
    result = {'energy_before_kj_mol': float(before), 'energy_after_kj_mol': float(after),
              'maximum_force_kj_mol_nm': maximum_force, 'constraint_count': system.getNumConstraints(),
              'maximum_relative_constraint_error': constraint_error,
              'minimum_intermolecular_heavy_distance_angstrom': minimum, 'closest_atoms_zero_based': pair,
              'minimization_seconds': elapsed, 'peptide_heavy_restraint_count': restraint.getNumParticles(),
              'rigid_water': water,
              'max_iterations': 100, 'openmm_version': mm.version.version, 'platform': 'CPU', 'threads': 1}
    print(json.dumps(result, allow_nan=False), flush=True)
    if after >= before or constraint_error > 1e-4 or minimum < 2.0 or maximum_force > 2500:
        raise ValueError('the preparation screens did not all pass')
    del context, integrator, system, top, nonbonded, restraint
    gc.collect()
    structure = parmed.load_file(str(TOP), xyz=str(CRD))
    structure.coordinates = xyz
    structure.save(str(OUT/'candidate.inpcrd'))


def main():
    OUT.mkdir(parents=True, exist_ok=False)
    inputs = [Path(__file__).resolve(), Path(rigid.__file__).resolve(), PROTOCOL, FOLLOWUP, BUDGET,
              SECOND, LONGER, RIGID_PROTOCOL, RIGID_LONG, RIGID_FAILED, RIGID_AUDIT, STAGE1,
              RESTART_CHECK, INITIAL, STATIC, AUDIT, TOP, CRD]
    report = {'schema_version': 1, 'status': 'failed', 'input_sha256': {str(p): bounded.sha(p) for p in inputs},
              'run': None, 'failure': None}
    try:
        def limit():
            resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))
        command = [sys.executable, str(Path(__file__).resolve()), 'child']
        env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        start = time.monotonic()
        with (OUT/'minimize.stdout').open('xb') as stdout, (OUT/'minimize.stderr').open('xb') as stderr:
            process = subprocess.Popen(command, cwd=OUT, env=env, stdout=stdout, stderr=stderr,
                                       stdin=subprocess.DEVNULL, preexec_fn=limit)
            timed_out = False
            while True:
                pid, status, usage = os.wait4(process.pid, os.WNOHANG)
                if pid:
                    break
                if time.monotonic()-start >= 240:
                    timed_out = True
                    process.kill()
                    _, status, usage = os.wait4(process.pid, 0)
                    break
                time.sleep(.05)
        run = {'command': command, 'directory': str(OUT), 'exit_code': os.waitstatus_to_exitcode(status),
               'timed_out': timed_out, 'wall_seconds': time.monotonic()-start,
               'peak_rss_kib': usage.ru_maxrss, 'stdout_sha256': bounded.sha(OUT/'minimize.stdout'),
               'stderr_sha256': bounded.sha(OUT/'minimize.stderr')}
        report['run'] = run
        stdout = (OUT/'minimize.stdout').read_text()
        if stdout.strip():
            report['measurements'] = json.loads(stdout)
        if run['exit_code'] != 0 or run['timed_out']:
            raise ValueError('minimization failed or exceeded the resource limit; see retained stderr')
        report['output_sha256'] = bounded.sha(OUT/'candidate.inpcrd')
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = str(error)
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'], 'run': report['run']}))
    if report['status'] != 'passed':
        sys.exit(1)


if __name__ == '__main__':
    child() if sys.argv[1:] == ['child'] else main()
