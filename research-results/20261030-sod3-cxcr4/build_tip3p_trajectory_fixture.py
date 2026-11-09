#!/usr/bin/env python3
"""Create a small independent TIP3P XML-to-Amber trajectory fixture."""
import json
from pathlib import Path
import resource
import sys

import numpy as np
import openmm as mm
from openmm import app, unit
import parmed

import validate_popc_source_gromacs as base

ROOT = base.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-engine'
PROTOCOL = GATE/'TIP3P_TRAJECTORY_PROTOCOL.md'
OUT = ROOT/'dev_archive/generated/tip3p-trajectory-fixture-cell-fix-20261109'
REPORT = GATE/'tip3p-trajectory-fixture-cell-fix.json'
FOLLOWUP = GATE/'TIP3P_FIXTURE_CELL_FOLLOWUP.md'
FAILED = GATE/'tip3p-molecular-trajectories.json'
XML = Path(app.__file__).resolve().parent/'data/amber14/tip3p.xml'


def snapshot(system):
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    particles = []
    for i in range(system.getNumParticles()):
        q, sigma, eps = nb.getParticleParameters(i)
        particles.append([system.getParticleMass(i).value_in_unit(unit.dalton),
                          q.value_in_unit(unit.elementary_charge), sigma.value_in_unit(unit.nanometer),
                          eps.value_in_unit(unit.kilojoule_per_mole)])
    exceptions = {}
    for i in range(nb.getNumExceptions()):
        a, b, q, sigma, eps = nb.getExceptionParameters(i)
        key = tuple(sorted((int(a), int(b))))
        if key in exceptions:
            raise ValueError('duplicate nonbonded exception')
        exceptions[key] = (q.value_in_unit(unit.elementary_charge**2),
                           eps.value_in_unit(unit.kilojoule_per_mole))
    return np.array(particles), exceptions


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite a prior water fixture')
    OUT.mkdir(parents=True)
    files = [Path(__file__).resolve(), PROTOCOL, FOLLOWUP, FAILED, XML, ROOT/'Cargo.lock']
    report = {'schema_version': 1, 'status': 'failed', 'failure': None,
              'input_sha256': {str(p): base.sha(p) for p in files}}
    try:
        ff = app.ForceField('amber14/tip3p.xml')
        modeller = app.Modeller(app.Topology(), []*unit.nanometer)
        modeller.addSolvent(ff, boxSize=mm.Vec3(1.55, 1.55, 1.55)*unit.nanometer)
        pdb_path = OUT/'tip3p.pdb'
        with pdb_path.open('x') as f:
            app.PDBFile.writeFile(modeller.topology, modeller.positions, f, keepIds=True)
        pdb = app.PDBFile(str(pdb_path))
        atoms = list(pdb.topology.atoms())
        residues = list(pdb.topology.residues())
        if len(atoms) != 342 or len(residues) != 114 or any(
                len(list(r.atoms())) != 3 or [a.element.symbol for a in r.atoms()] != ['O', 'H', 'H']
                for r in residues):
            raise ValueError('water model identity or atom ordering differs')
        xml_system = ff.createSystem(pdb.topology, nonbondedMethod=app.NoCutoff, rigidWater=False,
                                     constraints=None, removeCMMotion=False)
        structure = parmed.openmm.load_topology(pdb.topology, xml_system, xyz=pdb.positions)
        structure.box = [15.5, 15.5, 15.5, 90., 90., 90.]
        top_path, crd_path = OUT/'tip3p.prmtop', OUT/'tip3p.inpcrd'
        structure.save(str(top_path))
        structure.save(str(crd_path))
        amber_top, amber_crd = app.AmberPrmtopFile(str(top_path)), app.AmberInpcrdFile(str(crd_path))
        boxes = [pdb.topology.getPeriodicBoxVectors(), amber_top.topology.getPeriodicBoxVectors(), amber_crd.boxVectors]
        if any(box is None or not np.allclose(np.asarray(box.value_in_unit(unit.nanometer)),
                                              np.eye(3)*1.55, rtol=0, atol=1e-7) for box in boxes):
            raise ValueError('PDB, topology and restart boxes do not match')
        amber_system = amber_top.createSystem(nonbondedMethod=app.NoCutoff, rigidWater=False,
                                              constraints=None, removeCMMotion=False)
        expected, old_exceptions = snapshot(xml_system)
        actual, new_exceptions = snapshot(amber_system)
        if expected.shape != actual.shape or not np.allclose(expected[:, [0, 1, 3]], actual[:, [0, 1, 3]], rtol=0, atol=1e-8):
            raise ValueError('particle masses, charges or epsilon changed during Amber export')
        if not np.allclose(expected[expected[:, 3] > 0, 2], actual[expected[:, 3] > 0, 2], rtol=0, atol=1e-8):
            raise ValueError('active-particle sigma changed during Amber export')
        if old_exceptions != new_exceptions or len(new_exceptions) != 3*len(residues):
            raise ValueError('water exclusions changed during Amber export')
        xyz = np.asarray(pdb.positions.value_in_unit(unit.nanometer))
        serialized = np.asarray(amber_crd.positions.value_in_unit(unit.nanometer))
        if xyz.shape != (342, 3) or np.max(np.abs(xyz-serialized)) > 1e-7 or abs(float(np.sum(actual[:, 1]))) > 1e-5:
            raise ValueError('coordinates or net charge changed')
        report.update({'atoms': len(atoms), 'waters': len(residues), 'charge_e': float(np.sum(actual[:, 1])),
                       'box_nm': [1.55, 1.55, 1.55],
                       'max_position_difference_nm': float(np.max(np.abs(xyz-serialized))),
                       'excluded_pairs': len(new_exceptions), 'openmm_version': mm.version.version,
                       'parmed_version': parmed.__version__,
                       'output_sha256': {str(p): base.sha(p) for p in (pdb_path, top_path, crd_path)}})
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = str(error)
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'atoms', 'waters', 'charge_e', 'excluded_pairs')}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
    main()
