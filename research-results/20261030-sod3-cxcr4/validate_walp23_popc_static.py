#!/usr/bin/env python3
"""Compare the exploratory combined assembly with a separately assembled reference."""
import json
from pathlib import Path
import sys

import numpy as np
import openmm as mm
from openmm import app, unit

import validate_popc_source_gromacs as bounded
import validate_walp23_water as checks

ROOT, GATE = bounded.ROOT, bounded.GATE
ASSEMBLY = ROOT/'dev_archive/generated/walp23-popc-exception-repair-20261108'
PEPTIDE = GATE/'walp23-cleaned-scaffold.pdb'
PRIOR = GATE/'walp23-popc-exception-repair.json'
CROSS = GATE/'walp23-popc-cross-lj.json'
PROTOCOL = GATE/'WALP23_POPC_STATIC_REFERENCE_PROTOCOL.md'
OUT = ROOT/'dev_archive/generated/walp23-popc-static-reference-20261108'
REPORT = GATE/'walp23-popc-static-reference.json'
BINARY = ROOT/'target/release/examples/phase2_pme_configured_virial'
DATA = Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml'


def reference(accuracy):
    mapping = json.loads((ASSEMBLY/'mapping.json').read_text())['retained_source_atom_indices']
    peptide = app.PDBFile(str(PEPTIDE))
    caps = [r for r in peptide.topology.residues() if r.name == 'NH2']
    if len(caps) != 1:
        raise ValueError('terminal amide is missing')
    caps[0].name = 'NHE'
    peptide_system = app.ForceField('amber14/protein.ff14SB.xml').createSystem(
        peptide.topology, nonbondedMethod=app.NoCutoff, constraints=None,
        rigidWater=False, removeCMMotion=False)
    source_system = app.AmberPrmtopFile(str(bounded.AMBER)).createSystem(
        nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False, removeCMMotion=False)
    npep = peptide_system.getNumParticles()
    if npep != 373 or len(mapping) != len(set(mapping)) or mapping != sorted(mapping):
        raise ValueError('invalid source mapping')
    combined = mm.System()
    for i in range(npep):
        combined.addParticle(peptide_system.getParticleMass(i))
    for i in mapping:
        combined.addParticle(source_system.getParticleMass(i))
    source_map = {old: npep+new for new, old in enumerate(mapping)}
    peptide_map = {i: i for i in range(npep)}
    nb = mm.NonbondedForce()
    bond, angle, torsion = mm.HarmonicBondForce(), mm.HarmonicAngleForce(), mm.PeriodicTorsionForce()
    for system, index, selected in ((peptide_system, peptide_map, list(range(npep))),
                                    (source_system, source_map, mapping)):
        nonbonded = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
        for i in selected:
            nb.addParticle(*nonbonded.getParticleParameters(i))
        for i in range(nonbonded.getNumExceptions()):
            a, b, q, sigma, epsilon = nonbonded.getExceptionParameters(i)
            if int(a) in index and int(b) in index:
                nb.addException(index[int(a)], index[int(b)], q, sigma, epsilon)
        for force in system.getForces():
            if isinstance(force, mm.HarmonicBondForce):
                for i in range(force.getNumBonds()):
                    a, b, length, k = force.getBondParameters(i)
                    if int(a) in index and int(b) in index:
                        bond.addBond(index[int(a)], index[int(b)], length, k)
            elif isinstance(force, mm.HarmonicAngleForce):
                for i in range(force.getNumAngles()):
                    a, b, c, theta, k = force.getAngleParameters(i)
                    if all(int(x) in index for x in (a, b, c)):
                        angle.addAngle(index[int(a)], index[int(b)], index[int(c)], theta, k)
            elif isinstance(force, mm.PeriodicTorsionForce):
                for i in range(force.getNumTorsions()):
                    a, b, c, d, period, phase, k = force.getTorsionParameters(i)
                    if all(int(x) in index for x in (a, b, c, d)):
                        torsion.addTorsion(index[int(a)], index[int(b)], index[int(c)], index[int(d)], period, phase, k)
            elif not isinstance(force, mm.NonbondedForce):
                raise ValueError(f'unsupported source force {type(force).__name__}')
    nb.setNonbondedMethod(mm.NonbondedForce.Ewald)
    nb.setCutoffDistance(1*unit.nanometer)
    nb.setEwaldErrorTolerance(float(accuracy))
    nb.setUseDispersionCorrection(False)
    for force in (nb, bond, angle, torsion):
        combined.addForce(force)
    restart = app.AmberInpcrdFile(str(ASSEMBLY/'walp23-popc.inpcrd'))
    source_restart = app.AmberInpcrdFile(str(bounded.CRD))
    xyz = np.asarray(restart.positions.value_in_unit(unit.nanometer))
    source_xyz = np.asarray(source_restart.positions.value_in_unit(unit.nanometer))
    old_peptide = np.asarray(peptide.positions.value_in_unit(unit.nanometer))
    if xyz.shape != (30976, 3) or combined.getNumParticles() != len(xyz):
        raise ValueError('assembled atom count differs')
    source_error = float(np.max(np.abs(xyz[npep:]-source_xyz[mapping])))
    old_distances = np.linalg.norm(old_peptide[:, None, :]-old_peptide[None, :, :], axis=2)
    new_distances = np.linalg.norm(xyz[:npep, None, :]-xyz[None, :npep, :], axis=2)
    peptide_distance_error = float(np.max(np.abs(old_distances-new_distances)))
    box = np.asarray(restart.boxVectors.value_in_unit(unit.nanometer))
    source_box = np.asarray(source_restart.boxVectors.value_in_unit(unit.nanometer))
    box_error = float(np.max(np.abs(box-source_box)))
    if source_error > 1e-7 or peptide_distance_error > 1e-6 or box_error > 1e-7:
        raise ValueError('coordinates, rigid peptide placement, or cell differ')
    combined.setDefaultPeriodicBoxVectors(*restart.boxVectors)
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    context = mm.Context(combined, integrator, mm.Platform.getPlatformByName('Reference'))
    context.setPositions(restart.positions)
    state = context.getState(getEnergy=True, getForces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
    np.savez(OUT/f'reference-{accuracy}.npz', energy=energy, forces=forces)
    print(json.dumps({'energy': float(energy), 'atoms': len(xyz), 'exceptions': nb.getNumExceptions(),
                      'source_position_error_nm': source_error, 'peptide_distance_error_nm': peptide_distance_error,
                      'box_error_nm': box_error, 'bond_count': bond.getNumBonds(),
                      'angle_count': angle.getNumAngles(), 'torsion_count': torsion.getNumTorsions()}))


def parse_gumol(n):
    lines = (OUT/'gumol.stdout').read_text().splitlines()
    if len(lines) != n+4 or lines[0].split()[0] != 'energy':
        raise ValueError('missing Gumol energy, force or virial')
    rows = [line.split() for line in lines[1:n+1]]
    if any(len(row) != 4 or row[0] != 'force' for row in rows):
        raise ValueError('invalid Gumol force labels')
    energy = float(lines[0].split()[1])
    if not np.isfinite(energy):
        raise ValueError('nonfinite Gumol energy')
    return energy, np.asarray([[float(x) for x in row[1:]] for row in rows])


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite prior result')
    prior, cross = json.loads(PRIOR.read_text()), json.loads(CROSS.read_text())
    if prior['status'] != 'passed' or cross['status'] != 'passed':
        raise ValueError('assembly or cross-type audit failed')
    for name, digest in prior['output_sha256'].items():
        if bounded.sha(Path(name)) != digest:
            raise ValueError(f'assembly output changed: {name}')
    OUT.mkdir(parents=True)
    files = [Path(__file__).resolve(), Path(bounded.__file__).resolve(), Path(checks.__file__).resolve(),
             PROTOCOL, PRIOR, CROSS, PEPTIDE, DATA, bounded.AMBER, bounded.CRD, BINARY, ROOT/'Cargo.lock',
             ASSEMBLY/'mapping.json', ASSEMBLY/'walp23-popc.prmtop', ASSEMBLY/'walp23-popc.inpcrd',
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
        for accuracy in ('1e-9', '1e-10'):
            execute([sys.executable, __file__, 'reference', accuracy], f'reference-{accuracy}')
        execute([BINARY, ASSEMBLY/'walp23-popc.prmtop', ASSEMBLY/'walp23-popc.inpcrd', '1e-9'], 'gumol')
        loose, tight = np.load(OUT/'reference-1e-9.npz'), np.load(OUT/'reference-1e-10.npz')
        n = prior['result']['atoms']
        energy, forces = parse_gumol(n)
        ref_energy = float(tight['energy'])
        report['energies_kj_mol'] = {'gumol': energy, 'reference': ref_energy}
        report['energy_error'] = abs(energy-ref_energy)
        report['energy_limit'] = .01+1e-5*abs(ref_energy)
        report['reference_energy_error'] = abs(float(loose['energy'])-ref_energy)
        report['reference_energy_limit'] = 1e-5+1e-7*abs(ref_energy)
        report['force'] = checks.compare(forces, tight['forces'], n, .01, 1e-4)
        report['reference_force'] = checks.compare(loose['forces'], tight['forces'], n, 1e-5, 1e-7)
        if any(bounded.sha(p) != pins[str(p)] for p in files):
            raise ValueError('input changed during calculation')
        passed = (report['energy_error'] <= report['energy_limit'] and
                  report['reference_energy_error'] <= report['reference_energy_limit'] and
                  report['force']['components_over_limit'] == 0 and
                  report['reference_force']['components_over_limit'] == 0)
        report['status'] = 'passed' if passed else 'failed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    report['output_sha256'] = {str(p): bounded.sha(p) for p in OUT.iterdir() if p.is_file()}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'energies_kj_mol', 'energy_error',
          'energy_limit', 'reference_energy_error', 'force', 'reference_force')}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == 'reference':
        reference(sys.argv[2])
    elif len(sys.argv) == 1:
        main()
    else:
        raise SystemExit('invalid mode')
