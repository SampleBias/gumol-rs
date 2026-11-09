#!/usr/bin/env python3
"""Construct and audit an idealized capped WALP23 scaffold; not a membrane run."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
OUT = ROOT/'dev_archive/generated/walp23-scaffold-amide-followup-20261108'
REPORT = GATE/'walp23-scaffold-amide-followup.json'
PROTOCOL = GATE/'WALP23_AMIDE_NAME_FOLLOWUP_PROTOCOL.md'
WHEEL = Path('/tmp/PeptideBuilder-1.1.0-py3-none-any.whl')
WHEEL_SHA = 'a0a26117bbaec96acca62aa37f3630f8bf2f3fb531c9b372b6be8745c966abdf'
BUILDER_PY = Path('/home/s4mpl3bi4s/Boltr/.venv/bin/python')
OPENMM_PY = ROOT/'dev_archive/generated/ewald-axis-convention-20261108/python-environment/bin/python'
SEQUENCE = 'GWWLALALALALALALALALWWA'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pdb_line(serial, name, resname, resid, xyz, element):
    x, y, z = xyz
    return (f'ATOM  {serial:5d} {name:>4s} {resname:3s} A{resid:4d}    '
            f'{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {element:>2s}  \n')


def heavy():
    sys.path.insert(0, str(OUT/'PeptideBuilder-1.1.0-py3-none-any.whl'))
    import Bio
    import PeptideBuilder
    import numpy as np
    from Bio.PDB import PDBParser
    from Bio.PDB.vectors import calc_dihedral

    seq = 'G'+SEQUENCE+'G'
    structure = PeptideBuilder.make_structure(seq, [-62.]*(len(seq)-1), [-41.]*(len(seq)-1), [180.]*(len(seq)-1))
    residues = list(structure.get_residues())
    if len(residues) != 25:
        raise ValueError('incorrect builder residue count')
    def angle(a, b, c, d):
        return float(np.degrees(calc_dihedral(*(x.get_vector() for x in (a, b, c, d)))))
    phi = [angle(residues[i-1]['C'], residues[i]['N'], residues[i]['CA'], residues[i]['C']) for i in range(1, 24)]
    psi = [angle(residues[i]['N'], residues[i]['CA'], residues[i]['C'], residues[i+1]['N']) for i in range(1, 24)]
    omega = [angle(residues[i]['CA'], residues[i]['C'], residues[i+1]['N'], residues[i+1]['CA']) for i in range(1, 23)]
    deviations = {'phi_degrees': max(abs(v+62.) for v in phi), 'psi_degrees': max(abs(v+41.) for v in psi),
                  'omega_degrees': max(abs(abs(v)-180.) for v in omega)}
    if max(deviations.values()) > .5:
        raise ValueError('ideal backbone angles do not match')
    lines, serial = [], 0
    for i, residue in enumerate(residues):
        if i == 0:
            selected = [('CH3', residue['CA']), ('C', residue['C']), ('O', residue['O'])]
            name = 'ACE'
        elif i == 24:
            selected = [('N', residue['N'])]
            name = 'NHE'
        else:
            selected = [(atom.name, atom) for atom in residue.get_atoms()]
            name = residue.resname
        for atom_name, atom in selected:
            serial += 1
            element = atom.element.strip().upper()
            lines.append(pdb_line(serial, atom_name, name, i+1, atom.coord, element))
    lines.append('TER\nEND\n')
    (OUT/'walp23-heavy.pdb').write_text(''.join(lines))
    written = list(PDBParser(QUIET=True).get_structure('walp', OUT/'walp23-heavy.pdb').get_residues())
    written_phi = [angle(written[i-1]['C'], written[i]['N'], written[i]['CA'], written[i]['C']) for i in range(1, 24)]
    written_psi = [angle(written[i]['N'], written[i]['CA'], written[i]['C'], written[i+1]['N']) for i in range(1, 24)]
    written_omega = [angle(written[i]['CA'], written[i]['C'], written[i+1]['N'], written[i+1]['CA']) for i in range(1, 23)]
    written_deviations = {'phi_degrees': max(abs(v+62.) for v in written_phi),
                          'psi_degrees': max(abs(v+41.) for v in written_psi),
                          'omega_degrees': max(abs(abs(v)-180.) for v in written_omega)}
    if max(written_deviations.values()) > .5:
        raise ValueError('serialized backbone angles do not match')
    print(json.dumps({'builder_sequence': seq, 'peptide_sequence': SEQUENCE, 'residues': len(residues),
                      'heavy_atoms': serial, 'max_angle_error_degrees': deviations,
                      'serialized_max_angle_error_degrees': written_deviations,
                      'biopython_version': Bio.__version__, 'numpy_version': np.__version__}))


def finalize():
    import numpy as np
    import openmm as mm
    from openmm import app, unit
    from openmm.app import element

    pdb = app.PDBFile(str(OUT/'walp23-heavy.pdb'))
    residues = list(pdb.topology.residues())
    if residues[-1].name != 'NH2' or [a.name for a in residues[-1].atoms()] != ['N']:
        raise ValueError('unexpected PDB terminal amide normalization')
    residues[-1].name = 'NHE'
    expected = ['ACE']+['GLY' if x == 'G' else 'TRP' if x == 'W' else 'LEU' if x == 'L' else 'ALA' for x in SEQUENCE]+['NHE']
    if [r.name for r in residues] != expected:
        raise ValueError('incorrect capped sequence')
    previous_c = next(a for a in residues[-2].atoms() if a.name == 'C')
    cap_n = next(a for a in residues[-1].atoms() if a.name == 'N')
    bonds = {frozenset((a.index, b.index)) for a, b in pdb.topology.bonds()}
    if frozenset((previous_c.index, cap_n.index)) not in bonds:
        pdb.topology.addBond(previous_c, cap_n)
    custom = OUT/'nhe-hydrogens.xml'
    custom.write_text('<Residues><Residue name="NHE"><H name="HN1" parent="N"/><H name="HN2" parent="N"/></Residue></Residues>\n')
    app.Modeller.loadHydrogenDefinitions(str(custom))
    ff = app.ForceField('amber14/protein.ff14SB.xml')
    model = app.Modeller(pdb.topology, pdb.positions)
    import random
    random.seed(20261108)
    model.addHydrogens(ff, platform=mm.Platform.getPlatformByName('Reference'))
    system = ff.createSystem(model.topology, nonbondedMethod=app.NoCutoff,
                             constraints=None, rigidWater=False, removeCMMotion=False)
    all_atoms, all_residues = list(model.topology.atoms()), list(model.topology.residues())
    if [r.name for r in all_residues] != expected:
        raise ValueError('capped sequence changed during hydrogen addition')
    if sorted(a.name for a in all_residues[-1].atoms()) != ['HN1', 'HN2', 'N']:
        raise ValueError('C-terminal amide atoms missing')
    bonded = {frozenset((a.index, b.index)) for a, b in model.topology.bonds()}
    for left, right in zip(all_residues[:-1], all_residues[1:]):
        carbon = next(a for a in left.atoms() if a.name == 'C')
        nitrogen = next(a for a in right.atoms() if a.name == 'N')
        if frozenset((carbon.index, nitrogen.index)) not in bonded:
            raise ValueError('missing peptide or cap bond')
    positions = np.asarray(model.positions.value_in_unit(unit.angstrom))
    if positions.shape != (system.getNumParticles(), 3) or not np.isfinite(positions).all():
        raise ValueError('invalid coordinates')
    heavy = [atom.index for atom in all_atoms if atom.element != element.hydrogen]
    original = np.asarray(pdb.positions.value_in_unit(unit.angstrom))
    if len(heavy) != len(original):
        raise ValueError('hydrogen addition changed heavy atom count')
    heavy_change = float(np.max(np.abs(positions[heavy]-original)))
    if heavy_change > 1e-8:
        raise ValueError('hydrogen addition changed heavy atom positions')
    closest = float('inf')
    for n, i in enumerate(heavy):
        for j in heavy[n+1:]:
            if frozenset((i, j)) not in bonded:
                closest = min(closest, float(np.linalg.norm(positions[i]-positions[j])))
    if closest < .8:
        raise ValueError(f'nonbonded heavy-atom overlap: {closest} A')
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    charge = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                 for i in range(system.getNumParticles()))
    if abs(charge) > 1e-5:
        raise ValueError(f'expected a neutral capped peptide; charge={charge}')
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    context.setPositions(model.positions)
    state = context.getState(getEnergy=True, getForces=True)
    energy = float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
    forces = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
    if not np.isfinite(energy) or not np.isfinite(forces).all():
        raise ValueError('nonfinite force-field evaluation')
    with (OUT/'walp23-capped-scaffold.pdb').open('x') as output:
        app.PDBFile.writeFile(model.topology, model.positions, output, keepIds=True)
    print(json.dumps({'atoms': system.getNumParticles(), 'residues': len(all_residues),
                      'charge_e': charge, 'closest_unbonded_heavy_atom_angstrom': closest,
                      'max_heavy_atom_position_change_angstrom': heavy_change,
                      'potential_kj_mol': energy, 'max_force_kj_mol_nm': float(np.max(np.abs(forces))),
                      'openmm_version': mm.version.version}))


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite prior attempt')
    if sha(WHEEL) != WHEEL_SHA:
        raise ValueError('PeptideBuilder wheel hash differs from published hash')
    OUT.mkdir(parents=True)
    shutil.copyfile(WHEEL, OUT/WHEEL.name)
    inputs = [Path(__file__).resolve(), PROTOCOL, GATE/'WALP23_SCAFFOLD_PROTOCOL.md',
              GATE/'walp23-scaffold.json', GATE/'walp23-before-amide-name.py.txt', OUT/WHEEL.name,
              ROOT/'dev_archive/generated/ewald-axis-convention-20261108/python-environment/lib/python3.12/site-packages/openmm/app/data/amber14/protein.ff14SB.xml']
    report = {'schema_version': 1, 'status': 'incomplete', 'input_sha256': {str(p): sha(p) for p in inputs},
              'failure': None, 'limitations': 'Idealized peptide-only scaffold, not a membrane, dynamics or physical validation.'}
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    try:
        for label, python in (('heavy', BUILDER_PY), ('finalize', OPENMM_PY)):
            result = subprocess.run([str(python), str(Path(__file__).resolve()), label], capture_output=True,
                                    text=True, env=env, timeout=120)
            (OUT/f'{label}.stdout').write_text(result.stdout)
            (OUT/f'{label}.stderr').write_text(result.stderr)
            if result.returncode != 0:
                raise RuntimeError(f'{label} failed: {result.stderr[-3000:]}')
            report[label] = json.loads(result.stdout)
        if any(sha(p) != report['input_sha256'][str(p)] for p in inputs):
            raise ValueError('input changed during preparation')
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
    if len(sys.argv) == 1:
        main()
    elif sys.argv[1] == 'heavy':
        heavy()
    elif sys.argv[1] == 'finalize':
        finalize()
    else:
        raise SystemExit('invalid mode')
