#!/usr/bin/env python3
"""Independent XML-to-Amber protein/water check; see the prospective protocol."""
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
import openmm as mm
from openmm import app, unit
import parmed as pmd

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
OUT = ROOT/'dev_archive/generated/villin-xml-amber-parsed-followup-20261108'
REPORT = GATE/'villin-xml-amber-parsed-followup.json'
PROTOCOL = GATE/'VILLIN_XML_AMBER_MASS_FOLLOWUP_PROTOCOL.md'
BINARY = ROOT/'target/release/examples/phase2_pme_configured_virial'
DATA = Path(app.__file__).resolve().parent/'data'
PDB = DATA/'test.pdb'
SEEDS = (None, 41123, 41137)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def xml_system(accuracy):
    pdb = app.PDBFile(str(PDB))
    ff = app.ForceField('amber14-all.xml', 'amber14/tip3p.xml')
    system = ff.createSystem(pdb.topology, nonbondedMethod=app.Ewald,
                             nonbondedCutoff=1*unit.nanometer, ewaldErrorTolerance=accuracy,
                             constraints=None, rigidWater=False, removeCMMotion=False)
    nonbonded = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nonbonded.setUseDispersionCorrection(False)
    return pdb, system, nonbonded


def prepare():
    pdb, system, nonbonded = xml_system(1e-10)
    if system.getNumParticles() != 8867 or system.getNumConstraints() != 0:
        raise ValueError('unexpected test structure or constraints')
    structure = pmd.openmm.load_topology(pdb.topology, system, xyz=pdb.positions)
    for i, atom in enumerate(structure.atoms):
        atom.mass = system.getParticleMass(i).value_in_unit(unit.dalton)
    structure.save(str(OUT/'villin.prmtop'), overwrite=False)
    original = np.asarray(pdb.positions.value_in_unit(unit.angstroms))
    for index, seed in enumerate(SEEDS):
        coordinates = original.copy()
        if seed is not None:
            coordinates += np.random.default_rng(seed).normal(0, 0.001, coordinates.shape)
        structure.coordinates = coordinates
        structure.save(str(OUT/f'frame{index}.inpcrd'), format='rst7', overwrite=False)
    converted = pmd.load_file(str(OUT/'villin.prmtop'))
    if len(converted.atoms) != system.getNumParticles():
        raise ValueError('atom count changed')
    masses, charges, names = [], [], []
    for i, (source, target) in enumerate(zip(pdb.topology.atoms(), converted.atoms)):
        mass = system.getParticleMass(i).value_in_unit(unit.dalton)
        charge = nonbonded.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
        masses.append(abs(mass-target.mass))
        charges.append(abs(charge-target.charge))
        if source.name != target.name or source.residue.name != target.residue.name:
            names.append(i)
    if names or max(masses) > 1e-4 or max(charges) > 1e-6:
        raise ValueError(f'atom mapping mismatch: names {names[:8]}, mass {max(masses)}, charge {max(charges)}')
    print(json.dumps({'atoms': len(converted.atoms), 'residues': pdb.topology.getNumResidues(),
                      'total_charge_e': sum(a.charge for a in converted.atoms),
                      'max_mass_difference_dalton': max(masses), 'max_charge_difference_e': max(charges),
                      'force_types': [type(f).__name__ for f in system.getForces()],
                      'openmm_version': mm.version.version, 'parmed_version': pmd.__version__}))


def reference(index, accuracy, control):
    _, system, nb = xml_system(float(accuracy))
    if control:
        for i in range(nb.getNumParticles()):
            charge, sigma, epsilon = nb.getParticleParameters(i)
            nb.setParticleParameters(i, charge*0.5, sigma, epsilon)
        for i in range(nb.getNumExceptions()):
            a, b, charge, sigma, epsilon = nb.getExceptionParameters(i)
            nb.setExceptionParameters(i, a, b, charge*0.25, sigma, epsilon)
    xyz = app.AmberInpcrdFile(str(OUT/f'frame{index}.inpcrd')).positions
    integrator = mm.VerletIntegrator(0.001*unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    context.setPositions(xyz)
    state = context.getState(getEnergy=True, getForces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
    name = 'control' if control else accuracy
    np.savez(OUT/f'reference-{index}-{name}.npz', energy=energy, forces=forces)
    print(json.dumps({'energy_kj_mol': float(energy), 'atoms': len(forces)}))


def limited():
    limit = 2*1024**3
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))


def run(command, name):
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    start = time.monotonic()
    with (OUT/f'{name}.stdout').open('xb') as stdout, (OUT/f'{name}.stderr').open('xb') as stderr:
        process = subprocess.Popen(command, stdout=stdout, stderr=stderr, env=env, preexec_fn=limited)
        timed_out = False
        while True:
            pid, status, usage = os.wait4(process.pid, os.WNOHANG)
            if pid:
                break
            if time.monotonic()-start >= 120:
                timed_out = True
                process.kill()
                _, status, usage = os.wait4(process.pid, 0)
                break
            time.sleep(.05)
    return {'command': command, 'exit_code': os.waitstatus_to_exitcode(status),
            'timed_out': timed_out, 'seconds': time.monotonic()-start,
            'peak_rss_kib': usage.ru_maxrss,
            'stdout_sha256': sha(OUT/f'{name}.stdout'), 'stderr_sha256': sha(OUT/f'{name}.stderr')}


def force_check(actual, expected, absolute, relative):
    if actual.shape != (8867, 3) or expected.shape != (8867, 3):
        raise ValueError('invalid force shape')
    if not np.isfinite(actual).all() or not np.isfinite(expected).all():
        raise ValueError('nonfinite force')
    diff = np.abs(actual-expected)
    return {'max_error': float(diff.max()), 'components_over_limit': int(np.sum(diff > absolute+relative*np.abs(expected))),
            'rms_error': float(np.sqrt(np.mean(diff*diff)))}


def gumol_output(index):
    lines = (OUT/f'gumol-{index}.stdout').read_text().splitlines()
    if len(lines) != 8871 or lines[0].split()[0] != 'energy':
        raise ValueError('Gumol output count or energy label')
    rows = [line.split() for line in lines[1:8868]]
    if any(len(row) != 4 or row[0] != 'force' for row in rows):
        raise ValueError('Gumol force labels')
    energy = float(lines[0].split()[1])
    if not np.isfinite(energy):
        raise ValueError('nonfinite energy')
    return energy, np.asarray([[float(x) for x in row[1:]] for row in rows])


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite a previous run')
    OUT.mkdir(parents=True)
    inputs = [Path(__file__).resolve(), PROTOCOL, GATE/'VILLIN_XML_AMBER_INDEPENDENT_PROTOCOL.md',
              GATE/'villin-xml-amber.json', GATE/'villin-before-mass-correction.py.txt',
              GATE/'villin-xml-amber-mass-followup.json', GATE/'villin-before-accuracy-parsing.py.txt',
              PDB, DATA/'amber14-all.xml',
              DATA/'amber14/protein.ff14SB.xml', DATA/'amber14/tip3p.xml', BINARY,
              ROOT/'examples/phase2_pme_configured_virial.rs', ROOT/'gumol-input/src/amber.rs',
              ROOT/'gumol-core/src/energy/global/pme.rs', ROOT/'Cargo.lock']
    report = {'schema_version': 1, 'status': 'incomplete', 'inputs_sha256': {str(p): sha(p) for p in inputs},
              'runs': [], 'cases': [], 'seeds': SEEDS}
    try:
        def execute(command, name):
            result = run(command, name)
            report['runs'].append(result)
            if result['exit_code'] != 0 or result['timed_out']:
                raise RuntimeError(f'{name} failed: {(OUT/f"{name}.stderr").read_text()[-2000:]}')
        execute([sys.executable, __file__, 'prepare'], 'prepare')
        report['preparation'] = json.loads((OUT/'prepare.stdout').read_text())
        energies = []
        for index in range(len(SEEDS)):
            for accuracy in ('1e-9', '1e-10'):
                execute([sys.executable, __file__, 'reference', str(index), accuracy], f'reference-{index}-{accuracy}')
            execute([str(BINARY), str(OUT/'villin.prmtop'), str(OUT/f'frame{index}.inpcrd'), '1e-9'], f'gumol-{index}')
            loose = np.load(OUT/f'reference-{index}-1e-9.npz')
            tight = np.load(OUT/f'reference-{index}-1e-10.npz')
            reference_energy, energy = float(tight['energy']), gumol_output(index)[0]
            forces = gumol_output(index)[1]
            energy_error = abs(energy-reference_energy)
            convergence_energy = abs(float(loose['energy'])-reference_energy)
            case = {'frame': index, 'reference_energy': reference_energy, 'gumol_energy': energy,
                    'energy_error': energy_error, 'energy_limit': .01+1e-5*abs(reference_energy),
                    'reference_energy_difference': convergence_energy,
                    'reference_energy_limit': 1e-5+1e-7*abs(reference_energy),
                    'force': force_check(forces, tight['forces'], .01, 1e-4),
                    'reference_force': force_check(loose['forces'], tight['forces'], 1e-5, 1e-7)}
            report['cases'].append(case)
            energies.append((energy, reference_energy))
        execute([sys.executable, __file__, 'reference', '0', '1e-9', 'control'], 'reference-control')
        control = np.load(OUT/'reference-0-control.npz')
        base = np.load(OUT/'reference-0-1e-10.npz')
        report['halved_charge_control'] = force_check(control['forces'], base['forces'], .01, 1e-4)
        report['energy_changes'] = []
        for e, r in energies[1:]:
            actual, expected = e-energies[0][0], r-energies[0][1]
            report['energy_changes'].append({'gumol': actual, 'reference': expected,
                                             'error': abs(actual-expected), 'limit': .01+1e-5*abs(expected)})
        passed = all(c['energy_error'] <= c['energy_limit'] and c['reference_energy_difference'] <= c['reference_energy_limit']
                     and c['force']['components_over_limit'] == 0 and c['reference_force']['components_over_limit'] == 0
                     for c in report['cases'])
        passed &= all(c['error'] <= c['limit'] for c in report['energy_changes'])
        passed &= report['halved_charge_control']['components_over_limit'] > 0
        report['status'] = 'passed' if passed else 'failed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    report['output_sha256'] = {str(p): sha(p) for p in OUT.iterdir() if p.is_file()}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'preparation', 'cases', 'energy_changes', 'halved_charge_control')}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    if len(sys.argv) == 1:
        main()
    elif sys.argv[1] == 'prepare':
        prepare()
    elif sys.argv[1] == 'reference':
        reference(int(sys.argv[2]), sys.argv[3], len(sys.argv) == 5 and sys.argv[4] == 'control')
    else:
        raise SystemExit('invalid mode')
