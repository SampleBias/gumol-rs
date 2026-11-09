#!/usr/bin/env python3
"""Make a minimized, constrained TIP3P fixture for the trajectory follow-up."""
import json
from pathlib import Path
import resource
import time

import numpy as np
import openmm as mm
from openmm import app, unit
import parmed

import build_tip3p_trajectory_fixture as original
import validate_popc_source_gromacs as base

ROOT = base.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-engine'
SOURCE = ROOT/'dev_archive/generated/tip3p-trajectory-fixture-cell-fix-20261109'
OUT = ROOT/'dev_archive/generated/tip3p-minimized-fixture-20261109'
REPORT = GATE/'tip3p-minimized-fixture.json'
PROTOCOL = GATE/'TIP3P_MINIMIZED_TRAJECTORY_FOLLOWUP.md'
PRIOR = GATE/'tip3p-trajectory-fixture-cell-fix.json'


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite prior fixture')
    previous = json.loads(PRIOR.read_text())
    if previous['status'] != 'passed' or base.sha(SOURCE/'tip3p.pdb') != previous['output_sha256'][str(SOURCE/'tip3p.pdb')]:
        raise ValueError('prior source PDB differs')
    OUT.mkdir(parents=True)
    paths = [Path(__file__).resolve(), Path(original.__file__).resolve(), PROTOCOL, PRIOR,
             GATE/'tip3p-independent-reference-1fs.json', GATE/'tip3p-independent-reference-2fs.json',
             SOURCE/'tip3p.pdb', original.XML]
    pins = {str(p): base.sha(p) for p in paths}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins}
    try:
        pdb, ff = app.PDBFile(str(SOURCE/'tip3p.pdb')), app.ForceField('amber14/tip3p.xml')
        system = ff.createSystem(pdb.topology, nonbondedMethod=app.Ewald, nonbondedCutoff=.7*unit.nanometer,
                                 ewaldErrorTolerance=1e-10, rigidWater=True, flexibleConstraints=True,
                                 removeCMMotion=False)
        if system.getNumParticles() != 342 or system.getNumConstraints() != 342:
            raise ValueError('unexpected rigid-water system')
        next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce)).setUseDispersionCorrection(False)
        integ = mm.VerletIntegrator(.001*unit.picoseconds)
        integ.setConstraintTolerance(1e-9)
        ctx = mm.Context(system, integ, mm.Platform.getPlatformByName('Reference'))
        ctx.setPositions(pdb.positions)
        ctx.applyConstraints(1e-9)
        before = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        start = time.monotonic()
        mm.LocalEnergyMinimizer.minimize(ctx, 10*unit.kilojoule_per_mole/unit.nanometer, 1000)
        elapsed = time.monotonic()-start
        state = ctx.getState(getEnergy=True, getPositions=True, getForces=True)
        after = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        positions = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
        forces = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
        if not np.isfinite(before) or not np.isfinite(after) or not np.isfinite(positions).all() or not np.isfinite(forces).all() or after >= before:
            raise ValueError('invalid or non-decreasing minimized state')
        box = np.array([1.55]*3)
        max_error = 0.
        for i in range(system.getNumConstraints()):
            a, b, target = system.getConstraintParameters(i)
            delta = positions[a]-positions[b]
            delta -= box*np.rint(delta/box)
            max_error = max(max_error, abs(np.linalg.norm(delta)/target.value_in_unit(unit.nanometer)-1))
        if max_error > 1e-4:
            raise ValueError('minimized constraint geometry exceeds limit')
        pdb_path = OUT/'tip3p.pdb'
        with pdb_path.open('x') as f:
            app.PDBFile.writeFile(pdb.topology, state.getPositions(), f, keepIds=True)
        topology = app.PDBFile(str(pdb_path))
        xml_system = ff.createSystem(topology.topology, nonbondedMethod=app.NoCutoff,
                                     rigidWater=False, constraints=None, removeCMMotion=False)
        structure = parmed.openmm.load_topology(topology.topology, xml_system, xyz=state.getPositions())
        structure.box = [15.5, 15.5, 15.5, 90., 90., 90.]
        top_path, crd_path = OUT/'tip3p.prmtop', OUT/'tip3p.inpcrd'
        structure.save(str(top_path))
        structure.save(str(crd_path))
        amber_top, amber_crd = app.AmberPrmtopFile(str(top_path)), app.AmberInpcrdFile(str(crd_path))
        converted = amber_top.createSystem(nonbondedMethod=app.NoCutoff, rigidWater=False,
                                           constraints=None, removeCMMotion=False)
        expected, old_exceptions = original.snapshot(xml_system)
        actual, new_exceptions = original.snapshot(converted)
        if (expected.shape != (342, 4) or not np.allclose(expected[:, [0, 1, 3]], actual[:, [0, 1, 3]], rtol=0, atol=1e-8) or
                not np.allclose(expected[expected[:, 3] > 0, 2], actual[expected[:, 3] > 0, 2], rtol=0, atol=1e-8) or
                old_exceptions != new_exceptions or len(new_exceptions) != 342):
            raise ValueError('converted particle parameters or exclusions differ')
        saved = np.asarray(amber_crd.positions.value_in_unit(unit.nanometer))
        for vectors in (topology.topology.getPeriodicBoxVectors(), amber_top.topology.getPeriodicBoxVectors(), amber_crd.boxVectors):
            if vectors is None or not np.allclose(vectors.value_in_unit(unit.nanometer), np.eye(3)*1.55, rtol=0, atol=1e-7):
                raise ValueError('exported periodic cell differs')
        if np.max(np.abs(saved-positions)) > 1e-7 or abs(float(np.sum(actual[:, 1]))) > 1e-5:
            raise ValueError('serialized coordinates or net charge differ')
        report.update({'atoms': 342, 'waters': 114, 'constraints': 342, 'excluded_pairs': len(new_exceptions),
                       'energy_before_kj_mol': float(before), 'energy_after_kj_mol': float(after),
                       'maximum_force_kj_mol_nm': float(np.max(np.linalg.norm(forces, axis=1))),
                       'force_component_rms_kj_mol_nm': float(np.sqrt(np.mean(forces**2))),
                       'maximum_relative_constraint_error': max_error, 'minimization_seconds': elapsed,
                       'pdb_coordinate_rounding_max_nm': float(np.max(np.abs(np.asarray(topology.positions.value_in_unit(unit.nanometer))-positions))),
                       'output_sha256': {str(p): base.sha(p) for p in (pdb_path, top_path, crd_path)}})
        if any(base.sha(p) != pins[str(p)] for p in paths):
            raise ValueError('input changed during preparation')
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = str(error)
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'energy_before_kj_mol',
          'energy_after_kj_mol', 'maximum_force_kj_mol_nm', 'force_component_rms_kj_mol_nm',
          'maximum_relative_constraint_error', 'minimization_seconds')}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
    main()
