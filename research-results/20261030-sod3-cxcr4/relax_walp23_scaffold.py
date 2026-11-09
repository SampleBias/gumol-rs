#!/usr/bin/env python3
"""Bounded restrained vacuum cleanup of the ideal WALP23 starting scaffold."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import openmm as mm
from openmm import app, unit
from openmm.app import element

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
PRIOR = GATE/'walp23-scaffold-amide-followup.json'
PROTOCOL = GATE/'WALP23_RESTRAINED_CLEANUP_PROTOCOL.md'
SOURCE = ROOT/'dev_archive/generated/walp23-scaffold-amide-followup-20261108/walp23-capped-scaffold.pdb'
OUT = ROOT/'dev_archive/generated/walp23-scaffold-cleanup-20261108'
REPORT = GATE/'walp23-scaffold-cleanup.json'
FORCEFIELD = Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def calculate():
    pdb = app.PDBFile(str(SOURCE))
    residues = list(pdb.topology.residues())
    if len(residues) != 25 or residues[0].name != 'ACE' or residues[-1].name != 'NH2':
        raise ValueError('input cap identity differs')
    residues[-1].name = 'NHE'
    ff = app.ForceField('amber14/protein.ff14SB.xml')
    system = ff.createSystem(pdb.topology, nonbondedMethod=app.NoCutoff,
                             constraints=None, rigidWater=False, removeCMMotion=False)
    if system.getNumParticles() != 373:
        raise ValueError('input atom count differs')
    for force in system.getForces():
        force.setForceGroup(0)
    anchor = mm.CustomExternalForce('0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)')
    anchor.addGlobalParameter('k', 1000.0)
    for name in ('x0', 'y0', 'z0'):
        anchor.addPerParticleParameter(name)
    initial = np.asarray(pdb.positions.value_in_unit(unit.nanometer))
    atoms = list(pdb.topology.atoms())
    selected = [atom.index for atom in atoms if atom.element != element.hydrogen and
                (atom.name in ('N', 'CA', 'C', 'O') or (atom.residue.name == 'ACE' and atom.name == 'CH3'))]
    if not selected:
        raise ValueError('missing restrained backbone')
    for index in selected:
        anchor.addParticle(index, initial[index].tolist())
    anchor.setForceGroup(1)
    system.addForce(anchor)
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    context.setPositions(pdb.positions)
    def energy(groups):
        return float(context.getState(getEnergy=True, groups=groups).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
    before = energy(1 << 0)
    mm.LocalEnergyMinimizer.minimize(context, tolerance=1*unit.kilojoule_per_mole/unit.nanometer, maxIterations=5000)
    state = context.getState(getPositions=True, getForces=True, getEnergy=True)
    after = energy(1 << 0)
    restraint = energy(1 << 1)
    pos = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    total_force = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
    physical_force = np.asarray(context.getState(getForces=True, groups=1 << 0).getForces(asNumpy=True)
                                .value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
    if not all(np.isfinite(a).all() for a in (pos, total_force, physical_force)) or not all(np.isfinite([before, after, restraint])):
        raise ValueError('nonfinite cleanup state')
    displacement = np.linalg.norm(pos-initial, axis=1)
    rms_total = float(np.sqrt(np.mean(total_force**2)))
    if after >= before or rms_total >= 10 or np.max(displacement[selected]) >= .2:
        raise ValueError(f'cleanup criteria failed: energies {before}, {after}; force RMS {rms_total}; max restrained displacement {np.max(displacement[selected])}')
    bonded = {frozenset((a.index, b.index)) for a, b in pdb.topology.bonds()}
    heavy = [a.index for a in atoms if a.element != element.hydrogen]
    closest = float('inf')
    for k, i in enumerate(heavy):
        for j in heavy[k+1:]:
            if frozenset((i, j)) not in bonded:
                closest = min(closest, float(np.linalg.norm(pos[i]-pos[j])*10))
    with (OUT/'walp23-cleaned-scaffold.pdb').open('x') as output:
        app.PDBFile.writeFile(pdb.topology, state.getPositions(), output, keepIds=True)
    reread = app.PDBFile(str(OUT/'walp23-cleaned-scaffold.pdb'))
    reread_atoms = list(reread.topology.atoms())
    reread_residues = list(reread.topology.residues())
    reread_bonds = {frozenset((a.index, b.index)) for a, b in reread.topology.bonds()}
    source_names = [r.name for r in residues[:-1]]+['NH2']
    if (len(reread_atoms) != len(atoms) or [r.name for r in reread_residues] != source_names or
            [a.name for a in reread_atoms] != [a.name for a in atoms] or reread_bonds != bonded):
        raise ValueError('serialized topology changed')
    print(json.dumps({'atoms': len(atoms), 'restrained_atoms': len(selected),
        'initial_physical_energy_kj_mol': before, 'final_physical_energy_kj_mol': after,
        'final_restraint_energy_kj_mol': restraint, 'total_force_rms_kj_mol_nm': rms_total,
        'physical_force_max_kj_mol_nm': float(np.max(np.abs(physical_force))),
        'max_restrained_displacement_nm': float(np.max(displacement[selected])),
        'heavy_displacement_rms_nm': float(np.sqrt(np.mean(displacement[heavy]**2))),
        'closest_unbonded_heavy_atom_angstrom': closest, 'openmm_version': mm.version.version}))


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite previous result')
    prior = json.loads(PRIOR.read_text())
    if prior['status'] != 'passed' or prior['output_sha256'][str(SOURCE)] != sha(SOURCE):
        raise ValueError('previous capped scaffold differs')
    OUT.mkdir(parents=True)
    inputs = [Path(__file__).resolve(), PROTOCOL, PRIOR, SOURCE, FORCEFIELD]
    report = {'schema_version': 1, 'status': 'incomplete', 'input_sha256': {str(p): sha(p) for p in inputs},
              'failure': None, 'timeout_seconds': 120}
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    try:
        run = subprocess.run([sys.executable, str(Path(__file__).resolve()), 'calculate'],
                             capture_output=True, text=True, timeout=120, env=env)
        (OUT/'stdout.txt').write_text(run.stdout)
        (OUT/'stderr.txt').write_text(run.stderr)
        report['exit_code'] = run.returncode
        if run.returncode != 0:
            raise RuntimeError(run.stderr[-3000:])
        report['result'] = json.loads(run.stdout)
        report['status'] = 'passed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    report['output_sha256'] = {str(p): sha(p) for p in OUT.iterdir() if p.is_file()}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps(report, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    if len(sys.argv) == 2 and sys.argv[1] == 'calculate':
        calculate()
    else:
        main()
