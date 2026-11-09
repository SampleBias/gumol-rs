#!/usr/bin/env python3
"""Independent ff14SB/TIP3P XML-to-Amber check on capped WALP23 in water."""
import json
import os
from pathlib import Path
import random
import sys

import numpy as np
import openmm as mm
from openmm import app, unit
import parmed as pmd

import validate_popc_source_gromacs as bounded

ROOT, GATE = bounded.ROOT, bounded.GATE
SOURCE = GATE/'walp23-cleaned-scaffold.pdb'
PRIOR = GATE/'walp23-scaffold-cleanup.json'
PROTOCOL = GATE/'WALP23_WATER_XML_AMBER_PROTOCOL.md'
OUT = ROOT/'dev_archive/generated/walp23-water-xml-amber-20261108'
REPORT = GATE/'walp23-water-xml-amber.json'
BINARY = ROOT/'target/release/examples/phase2_pme_configured_virial'
DATA = Path(app.__file__).resolve().parent/'data'


def forcefield():
    return app.ForceField('amber14/protein.ff14SB.xml', 'amber14/tip3p.xml')


def load_pdb(path):
    pdb = app.PDBFile(str(path))
    caps = [r for r in pdb.topology.residues() if r.name == 'NH2']
    if len(caps) != 1 or sorted(a.name for a in caps[0].atoms()) != ['HN1', 'HN2', 'N']:
        raise ValueError('missing or ambiguous C-terminal amide')
    caps[0].name = 'NHE'
    return pdb


def make_system(pdb, accuracy):
    system = forcefield().createSystem(pdb.topology, nonbondedMethod=app.Ewald,
                 nonbondedCutoff=1*unit.nanometer, ewaldErrorTolerance=accuracy,
                 constraints=None, rigidWater=False, removeCMMotion=False)
    nonbonded = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nonbonded.setUseDispersionCorrection(False)
    return system, nonbonded


def prepare():
    pdb = load_pdb(SOURCE)
    model = app.Modeller(pdb.topology, pdb.positions)
    random.seed(20261108)
    model.addSolvent(forcefield(), model='tip3p', padding=1.1*unit.nanometer, neutralize=False)
    with (OUT/'solvated.pdb').open('x') as output:
        app.PDBFile.writeFile(model.topology, model.positions, output, keepIds=True)
    solvated = load_pdb(OUT/'solvated.pdb')
    residues = list(solvated.topology.residues())
    waters = sum(r.name == 'HOH' for r in residues)
    if not 500 <= waters <= 15000:
        raise ValueError(f'unexpected solvent count {waters}')
    protein = [r.name for r in residues if r.name != 'HOH']
    expected = ['ACE']+['GLY' if x == 'G' else 'TRP' if x == 'W' else 'LEU' if x == 'L' else 'ALA'
                        for x in 'GWWLALALALALALALALALWWA']+['NHE']
    if protein != expected:
        raise ValueError('capped peptide sequence changed during solvation')
    box = solvated.topology.getPeriodicBoxVectors()
    lengths = np.diag(np.asarray(box.value_in_unit(unit.nanometer)))
    if not np.isfinite(lengths).all() or np.any(lengths <= 2):
        raise ValueError('invalid or too-small periodic box')
    system, nb = make_system(solvated, 1e-10)
    struct = pmd.openmm.load_topology(solvated.topology, system, xyz=solvated.positions)
    for i, atom in enumerate(struct.atoms):
        atom.mass = system.getParticleMass(i).value_in_unit(unit.dalton)
    struct.save(str(OUT/'walp23-water.prmtop'), overwrite=False)
    struct.save(str(OUT/'walp23-water.inpcrd'), format='rst7', overwrite=False)
    converted = pmd.load_file(str(OUT/'walp23-water.prmtop'))
    if len(converted.atoms) != system.getNumParticles():
        raise ValueError('export atom count changed')
    mass_errors, charge_errors = [], []
    for i, (source, target) in enumerate(zip(solvated.topology.atoms(), converted.atoms)):
        if source.name != target.name or source.residue.name != target.residue.name:
            raise ValueError(f'atom mapping differs at {i}')
        mass_errors.append(abs(system.getParticleMass(i).value_in_unit(unit.dalton)-target.mass))
        charge_errors.append(abs(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)-target.charge))
    charge = sum(a.charge for a in converted.atoms)
    if max(mass_errors) > 1e-4 or max(charge_errors) > 1e-6 or abs(charge) > 1e-5:
        raise ValueError('mass, charge, or neutrality check failed')
    print(json.dumps({'atoms': len(converted.atoms), 'waters': waters, 'box_nm': lengths.tolist(),
                      'net_charge_e': charge, 'max_mass_error_da': max(mass_errors),
                      'max_charge_error_e': max(charge_errors), 'openmm_version': mm.version.version,
                      'parmed_version': pmd.__version__}))


def reference(accuracy, control):
    pdb = load_pdb(OUT/'solvated.pdb')
    system, nb = make_system(pdb, float(accuracy))
    if control:
        for i in range(nb.getNumParticles()):
            q, sigma, eps = nb.getParticleParameters(i)
            nb.setParticleParameters(i, .5*q, sigma, eps)
        for i in range(nb.getNumExceptions()):
            a, b, q, sigma, eps = nb.getExceptionParameters(i)
            nb.setExceptionParameters(i, a, b, .25*q, sigma, eps)
    xyz = app.AmberInpcrdFile(str(OUT/'walp23-water.inpcrd')).positions
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    context.setPositions(xyz)
    state = context.getState(getEnergy=True, getForces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
    name = 'control' if control else accuracy
    np.savez(OUT/f'reference-{name}.npz', energy=energy, forces=forces)
    print(json.dumps({'energy': float(energy), 'atoms': len(forces)}))


def compare(actual, expected, n, absolute, relative):
    if actual.shape != (n, 3) or expected.shape != (n, 3) or not np.isfinite(actual).all() or not np.isfinite(expected).all():
        raise ValueError('invalid force arrays')
    error = np.abs(actual-expected)
    return {'max_error_kj_mol_nm': float(error.max()), 'rms_error_kj_mol_nm': float(np.sqrt(np.mean(error**2))),
            'components_over_limit': int(np.sum(error > absolute+relative*np.abs(expected)))}


def parse_gumol(n):
    lines = (OUT/'gumol.stdout').read_text().splitlines()
    if len(lines) != n+4 or lines[0].split()[0] != 'energy':
        raise ValueError('missing Gumol energy/forces/virial')
    rows = [line.split() for line in lines[1:n+1]]
    if any(len(row) != 4 or row[0] != 'force' for row in rows):
        raise ValueError('invalid Gumol force labels')
    energy = float(lines[0].split()[1])
    if not np.isfinite(energy):
        raise ValueError('nonfinite energy')
    return energy, np.asarray([[float(x) for x in row[1:]] for row in rows])


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite a prior result')
    prior = json.loads(PRIOR.read_text())
    archived = ROOT/'dev_archive/generated/walp23-scaffold-cleanup-20261108/walp23-cleaned-scaffold.pdb'
    if prior['status'] != 'passed' or prior['output_sha256'][str(archived)] != bounded.sha(SOURCE):
        raise ValueError('cleaned scaffold identity differs')
    OUT.mkdir(parents=True)
    files = [Path(__file__).resolve(), Path(bounded.__file__).resolve(), PRIOR, PROTOCOL, SOURCE, BINARY,
             DATA/'amber14/protein.ff14SB.xml', DATA/'amber14/tip3p.xml', ROOT/'Cargo.lock',
             ROOT/'gumol-input/src/amber.rs', ROOT/'gumol-core/src/energy/global/pme.rs']
    pins = {str(p): bounded.sha(p) for p in files}
    report = {'schema_version': 1, 'status': 'incomplete', 'failure': None, 'input_sha256': pins, 'runs': []}
    try:
        def execute(command, label):
            result = bounded.run(command, OUT, label)
            report['runs'].append(result)
            print(json.dumps({'step': label, 'exit': result['exit_code'], 'seconds': result['wall_seconds']}), flush=True)
            if result['exit_code'] != 0 or result['timed_out']:
                raise RuntimeError(f'{label} failed: {(OUT/f"{label}.stderr").read_text(errors="replace")[-3000:]}')
        execute([sys.executable, __file__, 'prepare'], 'prepare')
        report['preparation'] = json.loads((OUT/'prepare.stdout').read_text())
        n = report['preparation']['atoms']
        for accuracy in ('1e-9', '1e-10'):
            execute([sys.executable, __file__, 'reference', accuracy], f'reference-{accuracy}')
        execute([sys.executable, __file__, 'reference', '1e-9', 'control'], 'reference-control')
        execute([BINARY, OUT/'walp23-water.prmtop', OUT/'walp23-water.inpcrd', '1e-9'], 'gumol')
        loose, tight = np.load(OUT/'reference-1e-9.npz'), np.load(OUT/'reference-1e-10.npz')
        control = np.load(OUT/'reference-control.npz')
        energy, forces = parse_gumol(n)
        reference_energy = float(tight['energy'])
        report['energies_kj_mol'] = {'gumol': energy, 'reference': reference_energy}
        report['energy_error'] = abs(energy-reference_energy)
        report['energy_limit'] = .01+1e-5*abs(reference_energy)
        report['reference_energy_error'] = abs(float(loose['energy'])-reference_energy)
        report['reference_energy_limit'] = 1e-5+1e-7*abs(reference_energy)
        report['force'] = compare(forces, tight['forces'], n, .01, 1e-4)
        report['reference_force'] = compare(loose['forces'], tight['forces'], n, 1e-5, 1e-7)
        report['charge_control'] = compare(control['forces'], tight['forces'], n, .01, 1e-4)
        if any(bounded.sha(p) != pins[str(p)] for p in files):
            raise ValueError('input changed during comparison')
        passed = (report['energy_error'] <= report['energy_limit'] and
                  report['reference_energy_error'] <= report['reference_energy_limit'] and
                  report['force']['components_over_limit'] == 0 and
                  report['reference_force']['components_over_limit'] == 0 and
                  report['charge_control']['components_over_limit'] > 0)
        report['status'] = 'passed' if passed else 'failed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    report['output_sha256'] = {str(p): bounded.sha(p) for p in OUT.iterdir() if p.is_file()}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'preparation', 'energies_kj_mol',
          'energy_error', 'energy_limit', 'force', 'reference_force', 'charge_control')}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    if len(sys.argv) == 1:
        main()
    elif sys.argv[1] == 'prepare':
        prepare()
    elif sys.argv[1] == 'reference':
        reference(sys.argv[2], len(sys.argv) == 4 and sys.argv[3] == 'control')
    else:
        raise SystemExit('invalid mode')
