#!/usr/bin/env python3
"""Prepare and audit an exploratory WALP23/Lipid21 assembly; not a simulation."""
from collections import defaultdict
import json
import os
from pathlib import Path
import sys

import numpy as np
import openmm as mm
from openmm import app, unit
import parmed as pmd
from parmed.topologyobjects import NonbondedException, NonbondedExceptionType

import validate_popc_source_gromacs as bounded

ROOT, GATE = bounded.ROOT, bounded.GATE
PROTOCOL = GATE/'WALP23_POPC_ASSEMBLY_PROTOCOL.md'
PEPTIDE = GATE/'walp23-cleaned-scaffold.pdb'
PEPTIDE_PRIOR = GATE/'walp23-scaffold-cleanup.json'
POPC_PRIOR = GATE/'popc-source-gromacs-fine-followup.json'
OUT = ROOT/'dev_archive/generated/walp23-popc-exception-repair-20261108'
REPORT = GATE/'walp23-popc-exception-repair.json'
DATA = Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml'


def topology_snapshot(path):
    topology = app.AmberPrmtopFile(str(path))
    system = topology.createSystem(nonbondedMethod=app.NoCutoff, constraints=None,
                                   rigidWater=False, removeCMMotion=False)
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    particles = np.array([[system.getParticleMass(i).value_in_unit(unit.dalton),
                           nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge),
                           nb.getParticleParameters(i)[1].value_in_unit(unit.nanometer),
                           nb.getParticleParameters(i)[2].value_in_unit(unit.kilojoule_per_mole)]
                          for i in range(system.getNumParticles())])
    exceptions = {}
    for i in range(nb.getNumExceptions()):
        a, b, q, sigma, epsilon = nb.getExceptionParameters(i)
        key = tuple(sorted((int(a), int(b))))
        if key in exceptions:
            raise ValueError('duplicate exception')
        exceptions[key] = (q.value_in_unit(unit.elementary_charge**2),
                           sigma.value_in_unit(unit.nanometer), epsilon.value_in_unit(unit.kilojoule_per_mole))
    terms = defaultdict(list)
    for force in system.getForces():
        if isinstance(force, mm.HarmonicBondForce):
            for i in range(force.getNumBonds()):
                a, b, r, k = force.getBondParameters(i)
                terms[('bond', *sorted((int(a), int(b))))].append((r.value_in_unit(unit.nanometer),
                              k.value_in_unit(unit.kilojoule_per_mole/unit.nanometer**2)))
        elif isinstance(force, mm.HarmonicAngleForce):
            for i in range(force.getNumAngles()):
                a, b, c, theta, k = force.getAngleParameters(i)
                a, c = sorted((int(a), int(c)))
                terms[('angle', a, int(b), c)].append((theta.value_in_unit(unit.radian),
                              k.value_in_unit(unit.kilojoule_per_mole/unit.radian**2)))
        elif isinstance(force, mm.PeriodicTorsionForce):
            for i in range(force.getNumTorsions()):
                a, b, c, d, period, phase, k = force.getTorsionParameters(i)
                indexes = (int(a), int(b), int(c), int(d))
                indexes = min(indexes, indexes[::-1])
                terms[('torsion', *indexes)].append((int(period), phase.value_in_unit(unit.radian),
                                                     k.value_in_unit(unit.kilojoule_per_mole)))
        elif not isinstance(force, mm.NonbondedForce):
            raise ValueError(f'unsupported force type {type(force).__name__}')
    return particles, exceptions, terms


def remap_terms(source, indexes):
    mapped = defaultdict(list)
    for key, values in source.items():
        kind, *atoms = key
        if not all(i in indexes for i in atoms):
            continue
        atoms = tuple(indexes[i] for i in atoms)
        if kind == 'bond':
            atoms = tuple(sorted(atoms))
        elif kind == 'angle':
            a, c = sorted((atoms[0], atoms[2]))
            atoms = (a, atoms[1], c)
        else:
            atoms = min(atoms, atoms[::-1])
        mapped[(kind, *atoms)].extend(values)
    return mapped


def verify_terms(expected, actual):
    if expected.keys() != actual.keys():
        raise ValueError(f'bonded term keys differ: missing={len(expected.keys()-actual.keys())}, extra={len(actual.keys()-expected.keys())}')
    count, max_diff = 0, 0.0
    for key in expected:
        left, right = sorted(expected[key]), sorted(actual[key])
        if len(left) != len(right):
            raise ValueError(f'bonded term multiplicity differs: {key}')
        for old, new in zip(left, right):
            if not np.allclose(old, new, rtol=1e-7, atol=1e-7):
                raise ValueError(f'bonded parameters differ: {key}: {old} versus {new}')
            max_diff = max(max_diff, max(abs(a-b) for a, b in zip(old, new)))
            count += 1
    return count, max_diff


def verify_coefficients(old, new, old_indices, offset):
    old_types = old.parm_data['ATOM_TYPE_INDEX']
    new_types = new.parm_data['ATOM_TYPE_INDEX']
    mapping = sorted({(int(old_types[i])-1, int(new_types[j+offset])-1) for j, i in enumerate(old_indices)})
    def coefficients(parm, a, b):
        ntypes = parm.ptr('NTYPES')
        pair = int(parm.parm_data['NONBONDED_PARM_INDEX'][a*ntypes+b])-1
        if pair < 0:
            raise ValueError('unsupported negative Lennard-Jones pair index')
        return np.array([parm.parm_data['LENNARD_JONES_ACOEF'][pair], parm.parm_data['LENNARD_JONES_BCOEF'][pair]])
    worst, count = 0.0, 0
    for old_a, new_a in mapping:
        for old_b, new_b in mapping:
            left, right = coefficients(old, old_a, old_b), coefficients(new, new_a, new_b)
            if not np.allclose(left, right, rtol=1e-7, atol=1e-8):
                raise ValueError(f'LJ A/B coefficients changed: source types {old_a},{old_b}, {left}, {right}')
            worst = max(worst, float(np.max(np.abs(left-right))))
            count += 1
    return count, worst


def minimum_to_peptide(xyz, group, peptide_xyz, box):
    delta = xyz[group, None, :] - peptide_xyz[None, :, :]
    delta -= box*np.rint(delta/box)
    return float(np.sqrt(np.min(np.sum(delta*delta, axis=2))))


def prepare():
    pdb = app.PDBFile(str(PEPTIDE))
    residues = list(pdb.topology.residues())
    if len(residues) != 25 or residues[0].name != 'ACE' or residues[-1].name != 'NH2':
        raise ValueError('peptide caps or sequence differ')
    residues[-1].name = 'NHE'
    ff = app.ForceField('amber14/protein.ff14SB.xml')
    peptide_system = ff.createSystem(pdb.topology, nonbondedMethod=app.NoCutoff,
                                     constraints=None, rigidWater=False, removeCMMotion=False)
    protein = pmd.openmm.load_topology(pdb.topology, peptide_system, xyz=pdb.positions)
    for i, atom in enumerate(protein.atoms):
        atom.mass = peptide_system.getParticleMass(i).value_in_unit(unit.dalton)
    if len(protein.atoms) != 373:
        raise ValueError('unexpected peptide size')
    source = pmd.load_file(str(bounded.AMBER), xyz=str(bounded.CRD))
    if len(source.atoms) != 32512 or not np.allclose(source.box[3:], [90, 90, 90]):
        raise ValueError('unexpected source geometry')
    box = np.asarray(source.box[:3], dtype=float)
    if np.min(box) <= 20:
        raise ValueError('source box is too small for cutoff')
    groups = [list(range(i*134, (i+1)*134)) for i in range(128)]
    groups += [list(range(17152+i*3, 17152+(i+1)*3)) for i in range(5120)]
    owner = np.empty(len(source.atoms), dtype=int)
    for i, group in enumerate(groups):
        owner[group] = i
    if any(owner[b.atom1.idx] != owner[b.atom2.idx] for b in source.bonds):
        raise ValueError('proposed source groups split a bond')
    phosphors = []
    for group in groups[:128]:
        p = [i for i in group if source.atoms[i].atomic_number == 15]
        if len(p) != 1:
            raise ValueError('unexpected lipid phosphorus count')
        phosphors.append(p[0])
    xyz = np.asarray(source.coordinates, dtype=float)
    pz = np.mod(xyz[phosphors, 2], box[2])
    zmid = float(np.median(pz))
    ca = [a.index for a in pdb.topology.atoms() if a.name == 'CA']
    if len(ca) != 23:
        raise ValueError('expected 23 peptide alpha carbons')
    position = np.asarray(pdb.positions.value_in_unit(unit.angstrom))
    center = np.mean(position[ca], axis=0)
    _, _, vh = np.linalg.svd(position[ca]-center, full_matrices=False)
    axis = vh[0]
    if np.dot(axis, position[ca[-1]]-position[ca[0]]) < 0:
        axis = -axis
    anchor = np.array([1., 0., 0.]) if abs(axis[0]) < .8 else np.array([0., 1., 0.])
    xaxis = np.cross(anchor, axis)
    xaxis /= np.linalg.norm(xaxis)
    yaxis = np.cross(axis, xaxis)
    rotation = np.stack([xaxis, yaxis, axis])
    positioned = (position-center)@rotation.T + np.array([box[0]/2, box[1]/2, zmid])
    heavy_peptide = positioned[[i for i, atom in enumerate(protein.atoms) if atom.atomic_number > 1]]
    distances = []
    for group in groups:
        heavy = [i for i in group if source.atoms[i].atomic_number > 1]
        distances.append(minimum_to_peptide(xyz, heavy, heavy_peptide, box))
    leaflets = [0 if z < zmid else 1 for z in pz]
    removed_lipids = {i for i in range(128) if distances[i] < 2.5}
    count = [sum(leaflets[i] == side for i in removed_lipids) for side in (0, 1)]
    for side in (0, 1):
        while count[side] < max(count):
            candidates = [i for i in range(128) if leaflets[i] == side and i not in removed_lipids]
            chosen = min(candidates, key=lambda i: (distances[i], i))
            removed_lipids.add(chosen)
            count[side] += 1
    if min(count) == 0 or max(count) > 8:
        raise ValueError(f'unexpected lipid removal: {count}')
    removed_waters = {i for i in range(128, len(groups)) if distances[i] < 2.5}
    selected = [i for i in range(len(groups)) if i not in removed_lipids and i not in removed_waters]
    keep = [a for i in selected for a in groups[i]]
    if (5120-len(removed_waters)) < 20*(128-len(removed_lipids)):
        raise ValueError('insufficient remaining hydration')
    minimum = min(distances[i] for i in selected)
    if minimum < 2.5:
        raise ValueError('retained environment overlaps peptide')
    protein.coordinates = positioned
    protein.save(str(OUT/'peptide.prmtop'))
    old_particles, old_exceptions, old_terms = topology_snapshot(bounded.AMBER)
    environment = source[keep]
    environment.coordinates = xyz[keep]
    combined = protein + environment
    combined.coordinates = np.concatenate([positioned, xyz[keep]], axis=0)
    combined.box = source.box
    old_index = {old: new+len(protein.atoms) for new, old in enumerate(keep)}
    existing = {tuple(sorted((a.atom1.idx, a.atom2.idx))) for a in combined.adjusts}
    type_cache, restored = {}, 0
    for (i, j), (charge_product, sigma_nm, epsilon_kj) in old_exceptions.items():
        if i not in old_index or j not in old_index or (charge_product == 0.0 and epsilon_kj == 0.0):
            continue
        mapped = (old_index[i], old_index[j])
        if mapped in existing:
            raise ValueError(f'duplicate restored exception {mapped}')
        product = old_particles[i, 1]*old_particles[j, 1]
        if abs(product) < 1e-14:
            if abs(charge_product) > 1e-14:
                raise ValueError(f'unrepresentable exception charge product {i},{j}')
            charge_scale = 0.0
        else:
            charge_scale = charge_product/product
        rmin = sigma_nm*10.0*2.0**(1.0/6.0)
        key = (rmin, epsilon_kj/4.184, charge_scale)
        if key not in type_cache:
            pair_type = NonbondedExceptionType(*key)
            combined.adjust_types.append(pair_type)
            type_cache[key] = pair_type
        combined.adjusts.append(NonbondedException(combined.atoms[mapped[0]], combined.atoms[mapped[1]], type_cache[key]))
        existing.add(mapped)
        restored += 1
    combined.adjust_types.claim()
    combined.adjusts.claim()
    combined.save(str(OUT/'walp23-popc.prmtop'))
    combined.save(str(OUT/'walp23-popc.inpcrd'), format='rst7')
    result_topology = pmd.load_file(str(OUT/'walp23-popc.prmtop'))
    original = pmd.load_file(str(bounded.AMBER))
    peptide_parm = pmd.load_file(str(OUT/'peptide.prmtop'))
    pep_particles, pep_exceptions, pep_terms = topology_snapshot(OUT/'peptide.prmtop')
    new_particles, new_exceptions, new_terms = topology_snapshot(OUT/'walp23-popc.prmtop')
    npep = len(protein.atoms)
    expected_particles = np.concatenate([pep_particles, old_particles[keep]])
    particle_error = float(np.max(np.abs(expected_particles-new_particles)))
    if expected_particles.shape != new_particles.shape or not np.allclose(expected_particles, new_particles, rtol=0, atol=1e-8):
        raise ValueError(f'particle parameters differ: maximum {particle_error}')
    pep_index = {i: i for i in range(npep)}
    expected_exceptions = {(old_index[i], old_index[j]): values for (i, j), values in old_exceptions.items()
                           if i in old_index and j in old_index}
    expected_exceptions.update(pep_exceptions)
    if expected_exceptions.keys() != new_exceptions.keys():
        raise ValueError(f'exception pairs differ: missing {len(expected_exceptions.keys()-new_exceptions.keys())}, extra {len(new_exceptions.keys()-expected_exceptions.keys())}')
    exception_error = max((max(abs(a-b) for a,b in zip(values, new_exceptions[key]))
                           for key, values in expected_exceptions.items()), default=0.)
    if exception_error > 1e-8:
        raise ValueError(f'exception parameters differ: {exception_error}')
    combined_terms = remap_terms(old_terms, old_index)
    for key, values in remap_terms(pep_terms, pep_index).items():
        combined_terms[key].extend(values)
    term_count, term_error = verify_terms(combined_terms, new_terms)
    source_coeff_count, source_coeff_error = verify_coefficients(original, result_topology, keep, npep)
    peptide_coeff_count, peptide_coeff_error = verify_coefficients(peptide_parm, result_topology, list(range(npep)), 0)
    (OUT/'mapping.json').write_text(json.dumps({'retained_source_atom_indices': keep,
        'removed_lipid_indices': sorted(removed_lipids), 'removed_water_indices': sorted(i-128 for i in removed_waters)}, indent=2)+'\n')
    print(json.dumps({'atoms': len(combined.atoms), 'peptide_atoms': npep,
        'lipids': 128-len(removed_lipids), 'waters': 5120-len(removed_waters),
        'removed_lipids_by_leaflet': count, 'removed_waters': len(removed_waters),
        'restored_active_lipid_exceptions': restored,
        'minimum_peptide_environment_heavy_distance_angstrom': minimum,
        'box_angstrom': box.tolist(), 'particle_max_absolute_difference': particle_error,
        'exception_count': len(expected_exceptions), 'exception_max_absolute_difference': exception_error,
        'bonded_terms': term_count, 'bonded_parameter_max_absolute_difference': term_error,
        'source_lj_type_pairs_checked': source_coeff_count, 'source_lj_coefficient_max_difference': source_coeff_error,
        'peptide_lj_type_pairs_checked': peptide_coeff_count, 'peptide_lj_coefficient_max_difference': peptide_coeff_error,
        'openmm_version': mm.version.version, 'parmed_version': pmd.__version__}))


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite earlier assembly')
    peptide_prior, popc_prior = json.loads(PEPTIDE_PRIOR.read_text()), json.loads(POPC_PRIOR.read_text())
    original_peptide = ROOT/'dev_archive/generated/walp23-scaffold-cleanup-20261108/walp23-cleaned-scaffold.pdb'
    if peptide_prior['status'] != 'passed' or peptide_prior['output_sha256'][str(original_peptide)] != bounded.sha(PEPTIDE):
        raise ValueError('peptide source identity mismatch')
    if popc_prior['status'] != 'passed':
        raise ValueError('full POPC source comparison not passed')
    previous = json.loads((GATE/'popc-source-gromacs-residue-followup.json').read_text())
    for path in (bounded.AMBER, bounded.CRD):
        if previous['input_sha256'][str(path)] != bounded.sha(path):
            raise ValueError('POPC source identity mismatch')
    OUT.mkdir(parents=True)
    inputs = [Path(__file__).resolve(), Path(bounded.__file__).resolve(), PROTOCOL,
              GATE/'WALP23_POPC_EXCEPTION_REPAIR_PROTOCOL.md', GATE/'walp23-popc-assembly.json',
              GATE/'walp23-popc-exception-audit.json', GATE/'walp23-popc-pair-loss-inspection.json',
              GATE/'walp23-popc-before-exception-repair.py.txt', PEPTIDE_PRIOR,
              POPC_PRIOR, PEPTIDE, bounded.AMBER, bounded.CRD, DATA]
    pins = {str(p): bounded.sha(p) for p in inputs}
    report = {'schema_version': 1, 'status': 'incomplete', 'failure': None, 'input_sha256': pins,
              'limitations': 'Unminimized exploratory candidate; no membrane dynamics or ensemble validation.'}
    try:
        run = bounded.run([sys.executable, str(Path(__file__).resolve()), 'prepare'], OUT, 'prepare')
        report['run'] = run
        if run['exit_code'] != 0 or run['timed_out']:
            raise RuntimeError((OUT/'prepare.stderr').read_text(errors='replace')[-3500:])
        report['result'] = json.loads((OUT/'prepare.stdout').read_text())
        if any(bounded.sha(p) != pins[str(p)] for p in inputs):
            raise ValueError('input changed during assembly')
        report['status'] = 'passed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    report['output_sha256'] = {str(p): bounded.sha(p) for p in OUT.iterdir() if p.is_file()}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps(report, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    if len(sys.argv) == 2 and sys.argv[1] == 'prepare':
        prepare()
    else:
        main()
