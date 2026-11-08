#!/usr/bin/env python3
"""Compare a pinned POPC patch's retained Amber parameters to its full source."""
from collections import defaultdict
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from openmm import app, unit


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def system(path):
    return app.AmberPrmtopFile(str(path)).createSystem(
        nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)


def bonded(sys, mapping):
    result = defaultdict(list)
    for force in sys.getForces():
        name = type(force).__name__
        if name == 'HarmonicBondForce':
            count, getter, n = force.getNumBonds(), force.getBondParameters, 2
        elif name == 'HarmonicAngleForce':
            count, getter, n = force.getNumAngles(), force.getAngleParameters, 3
        elif name == 'PeriodicTorsionForce':
            count, getter, n = force.getNumTorsions(), force.getTorsionParameters, 4
        elif name in ('NonbondedForce', 'CMMotionRemover'):
            continue
        else:
            raise ValueError(f'unsupported OpenMM force: {name}')
        for i in range(count):
            params = getter(i)
            atoms = tuple(int(x) for x in params[:n])
            if any(a not in mapping for a in atoms):
                continue
            key = (name, *(mapping[a] for a in atoms))
            values = tuple(float(x.value_in_unit_system(unit.md_unit_system)) if unit.is_quantity(x)
                           else float(x) for x in params[n:])
            result[key].append(values)
    return {key: sorted(values) for key, values in result.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('source_topology', type=Path)
    args = parser.parse_args()
    manifest = json.loads((args.fixture/'fixture.json').read_text())
    if manifest['status'] != 'prepared' or sha(args.source_topology) != manifest['source_topology_sha256']:
        raise ValueError('source topology does not match prepared manifest')
    top, crd = args.fixture/'popc-smoke.prmtop', args.fixture/'popc-smoke.inpcrd'
    if sha(top) != manifest['topology_sha256'] or sha(crd) != manifest['coordinates_sha256']:
        raise ValueError('patch files do not match prepared manifest')
    source, patch = system(args.source_topology), system(top)
    keep = manifest['source_atom_indices_zero_based']
    if len(keep) != len(set(keep)) or len(keep) != patch.getNumParticles():
        raise ValueError('invalid source atom mapping')
    mapping = {old: new for new, old in enumerate(keep)}
    source_bonds, patch_bonds = bonded(source, mapping), bonded(patch, dict(enumerate(range(len(keep)))))
    if source_bonds.keys() != patch_bonds.keys():
        raise ValueError('retained valence term atom indices differ')
    max_difference, count = 0.0, 0
    for key, values in source_bonds.items():
        other = patch_bonds[key]
        if len(values) != len(other):
            raise ValueError(f'valence term multiplicity differs: {key}')
        for old, new in zip(values, other):
            if len(old) != len(new) or not np.allclose(old, new, rtol=1e-7, atol=1e-7):
                raise ValueError(f'valence parameters differ: {key}: {old} vs {new}')
            max_difference = max(max_difference, *(abs(a-b) for a, b in zip(old, new)))
            count += 1
    original_masses = np.array([source.getParticleMass(i).value_in_unit(unit.dalton) for i in keep])
    new_masses = np.array([patch.getParticleMass(i).value_in_unit(unit.dalton) for i in range(len(keep))])
    if not np.allclose(original_masses, new_masses, rtol=0, atol=1e-8):
        raise ValueError('atom masses differ')
    nonbonded = next(f for f in patch.getForces() if type(f).__name__ == 'NonbondedForce')
    charge = sum(nonbonded.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                 for i in range(patch.getNumParticles()))
    if abs(charge) > 0.001:
        raise ValueError('patch net charge exceeds neutral-fixture tolerance')
    coordinates = app.AmberInpcrdFile(str(crd))
    xyz = np.asarray(coordinates.positions.value_in_unit(unit.angstrom))
    box = np.asarray(manifest['cell_angstrom'])
    lengths = []
    for force in patch.getForces():
        if type(force).__name__ == 'HarmonicBondForce':
            for i in range(force.getNumBonds()):
                a, b, _, _ = force.getBondParameters(i)
                delta = xyz[int(a)] - xyz[int(b)]
                delta -= box * np.rint(delta/box)
                lengths.append(float(np.linalg.norm(delta)))
    if not lengths or max(lengths) > 2.5 or min(lengths) < 0.5:
        raise ValueError('covalent bond distances outside engineering sanity limits')
    result = {'status': 'passed', 'scope': 'retained masses and harmonic bond, harmonic angle and periodic torsion parameters; covalent-distance sanity',
              'source_topology_sha256': manifest['source_topology_sha256'],
              'topology_sha256': manifest['topology_sha256'], 'coordinates_sha256': manifest['coordinates_sha256'],
              'retained_valence_terms': count, 'max_absolute_parameter_difference_in_openmm_internal_units': max_difference,
              'net_charge_e': charge, 'neutrality_abs_tolerance_e': 0.001,
              'minimum_covalent_distance_angstrom': min(lengths), 'maximum_covalent_distance_angstrom': max(lengths),
              'limitations': 'Parameter and distance checks do not establish equilibrium, membrane correctness or independent application validation.'}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
