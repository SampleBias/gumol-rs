#!/usr/bin/env python3
"""Extract a whole-molecule, periodic POPC engineering patch from pinned Amber files.

This cropping operation does not equilibrate or validate the resulting membrane.
"""
import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit
import parmed
import rigid_water_constraints as rigid


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def minimum_heavy_distance(xyz, groups, masses, box):
    selected = np.flatnonzero(masses > 2.0)
    coords, ids = xyz[selected], groups[selected]
    best, pair = float('inf'), None
    for start in range(0, len(selected), 128):
        stop = min(start + 128, len(selected))
        delta = coords[start:stop, None, :] - coords[None, :, :]
        delta -= box * np.rint(delta / box)
        d2 = np.sum(delta * delta, axis=2)
        d2[ids[start:stop, None] == ids[None, :]] = np.inf
        index = np.unravel_index(np.argmin(d2), d2.shape)
        if d2[index] < best:
            best = float(d2[index])
            pair = [int(selected[start + index[0]]), int(selected[index[1]])]
    return best**0.5, pair


def maximum_constraint_error(system, xyz, box):
    """Check every in-memory or serialized constrained distance in Å."""
    if not np.isfinite(xyz).all() or not np.isfinite(box).all() or np.min(box) <= 0:
        raise ValueError('nonfinite positions or invalid cell')
    worst = 0.0
    for i in range(system.getNumConstraints()):
        a, b, target = system.getConstraintParameters(i)
        delta = xyz[a] - xyz[b]
        delta -= box * np.rint(delta / box)
        distance = target.value_in_unit(unit.angstrom)
        if not np.isfinite(distance) or distance <= 0:
            raise ValueError('invalid constraint target')
        worst = max(worst, abs(float(np.linalg.norm(delta)) / distance - 1.0))
    return worst


def parameter_snapshot(top):
    system = app.AmberPrmtopFile(str(top)).createSystem(
        nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)
    force = next(f for f in system.getForces() if f.__class__.__name__ == 'NonbondedForce')
    particles = [tuple(float(q.value_in_unit(u)) for q, u in zip(
        force.getParticleParameters(i), (unit.elementary_charge, unit.nanometer, unit.kilojoule_per_mole)))
        for i in range(force.getNumParticles())]
    exceptions = {}
    for i in range(force.getNumExceptions()):
        a, b, q, sig, eps = force.getExceptionParameters(i)
        key = tuple(sorted((int(a), int(b))))
        if key in exceptions:
            raise ValueError('duplicate nonbonded exception')
        exceptions[key] = (q.value_in_unit(unit.elementary_charge**2),
                           sig.value_in_unit(unit.nanometer), eps.value_in_unit(unit.kilojoule_per_mole))
    return np.asarray(particles), exceptions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('topology', type=Path)
    parser.add_argument('coordinates', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--topology-sha256', required=True)
    parser.add_argument('--coordinates-sha256', required=True)
    args = parser.parse_args()
    if sha(args.topology) != args.topology_sha256 or sha(args.coordinates) != args.coordinates_sha256:
        raise ValueError('source Amber files differ from supplied pins')
    if args.output.exists():
        raise FileExistsError('use a new output directory')
    source = parmed.load_file(str(args.topology), xyz=str(args.coordinates))
    if len(source.atoms) != 32512 or not np.allclose(source.box[3:], [90, 90, 90]):
        raise ValueError('unexpected source system or cell')
    original_box = np.asarray(source.box[:3], dtype=float)
    box = original_box * [0.5, 0.5, 1.0]
    xyz = np.asarray(source.coordinates, dtype=float)
    groups = [list(range(i * 134, (i + 1) * 134)) for i in range(128)]
    groups += [list(range(17152 + i * 3, 17152 + (i + 1) * 3)) for i in range(5120)]
    owner = np.empty(len(source.atoms), dtype=int)
    for i, group in enumerate(groups):
        owner[group] = i
    if any(owner[b.atom1.idx] != owner[b.atom2.idx] for b in source.bonds):
        raise ValueError('proposed selection splits a bonded molecule')
    anchors = []
    for i, group in enumerate(groups):
        number = 15 if i < 128 else 8
        candidates = [j for j in group if source.atoms[j].atomic_number == number]
        if len(candidates) != 1:
            raise ValueError('unexpected molecule composition or anchor')
        anchors.append(candidates[0])
    # A fixed rectangular patch, with anchors wrapped in the original cell.
    anchor_xyz = np.mod(xyz[anchors], original_box)
    selected_groups = [i for i, p in enumerate(anchor_xyz) if p[0] < box[0] and p[1] < box[1]]
    lipid_groups = [i for i in selected_groups if i < 128]
    water_groups = [i for i in selected_groups if i >= 128]
    zmid = np.median(anchor_xyz[:128, 2])
    leaflets = [sum(1 for i in lipid_groups if anchor_xyz[i, 2] < zmid),
                sum(1 for i in lipid_groups if anchor_xyz[i, 2] >= zmid)]
    if not 8 <= min(leaflets) or abs(leaflets[0] - leaflets[1]) > 4 or len(water_groups) < 20 * len(lipid_groups):
        raise ValueError(f'patch composition is outside smoke criteria: {leaflets}, {len(water_groups)} waters')
    keep = [j for i in selected_groups for j in groups[i]]
    # Restore each complete molecule using the source cell, anchored to the
    # selected periodic image. Breadth-first traversal also detects fragments.
    unwrapped = xyz.copy()
    for group_id in selected_groups:
        group = groups[group_id]
        anchor = anchors[group_id]
        unwrapped[anchor] = anchor_xyz[group_id]
        visited, queue = {anchor}, [anchor]
        for atom_index in queue:
            for neighbor in source.atoms[atom_index].bond_partners:
                j = neighbor.idx
                if j not in visited:
                    delta = xyz[j] - xyz[atom_index]
                    delta -= original_box * np.rint(delta / original_box)
                    unwrapped[j] = unwrapped[atom_index] + delta
                    visited.add(j)
                    queue.append(j)
        if visited != set(group):
            raise ValueError(f'molecule {group_id} is disconnected')
    selected_xyz = unwrapped[keep]
    selected_owner = owner[keep]
    masses = np.asarray([source.atoms[i].mass for i in keep])
    minimum, closest = minimum_heavy_distance(selected_xyz, selected_owner, masses, box)
    if minimum < 0.1:
        raise ValueError(f'initial periodic overlap {minimum:.4f} A is too severe to relax safely')
    patch = source[keep]
    patch.coordinates = selected_xyz
    patch.box = [*box, 90, 90, 90]
    args.output.mkdir(parents=True)
    top, crd = args.output/'popc-smoke.prmtop', args.output/'popc-smoke.inpcrd'
    patch.save(str(top))
    patch.save(str(crd))
    # Verify all retained nonbonded particles and pair exceptions after writing.
    old_particles, old_exceptions = parameter_snapshot(args.topology)
    new_particles, new_exceptions = parameter_snapshot(top)
    if not np.allclose(new_particles, old_particles[keep], rtol=0, atol=1e-8):
        raise ValueError('retained nonbonded particle parameters changed')
    index = {old: new for new, old in enumerate(keep)}
    expected = {(index[i], index[j]): values for (i, j), values in old_exceptions.items()
                if i in index and j in index}
    if expected.keys() != new_exceptions.keys():
        raise ValueError('retained exception pairs changed')
    max_delta = max((max(abs(a-b) for a, b in zip(value, new_exceptions[key]))
                     for key, value in expected.items()), default=0.0)
    if max_delta > 1e-8:
        raise ValueError(f'retained exception parameters changed: {max_delta}')
    # The crop creates artificial seam clashes. Resolve them with an explicit,
    # finite OpenMM minimization at fixed cell before attempting dynamics.
    amber = app.AmberPrmtopFile(str(top))
    system = amber.createSystem(
        nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds, rigidWater=True)
    # This converted Amber topology has O-H bonds and an H-O-H angle but no
    # H-H bond. OpenMM's Amber reader does not add H-H constraints here even
    # with rigidWater=True, so reconstruct them explicitly and audit them.
    water_constraints, _ = rigid.ensure_rigid_water(system, amber.topology)
    if water_constraints['waters'] != len(water_groups):
        raise ValueError('water constraint count differs from selected water molecules')
    integrator = mm.VerletIntegrator(0.001 * unit.picoseconds)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('CPU'), {'Threads': '1'})
    restart = app.AmberInpcrdFile(str(crd))
    context.setPositions(restart.positions)
    context.applyConstraints(1e-8)
    energy_before = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    started = time.monotonic()
    mm.LocalEnergyMinimizer.minimize(context, 10 * unit.kilojoule_per_mole / unit.nanometer, 1000)
    elapsed = time.monotonic() - started
    state = context.getState(getEnergy=True, getPositions=True, getForces=True)
    energy_after = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    force = np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer))
    relaxed = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
    constraint_error = maximum_constraint_error(system, relaxed, box)
    maximum_force = float(np.max(np.linalg.norm(force, axis=1)))
    relaxed_minimum, relaxed_closest = minimum_heavy_distance(relaxed, selected_owner, masses, box)
    if not np.isfinite(energy_before) or not np.isfinite(energy_after) or not np.all(np.isfinite(force)) or energy_after >= energy_before:
        raise ValueError('minimization produced non-finite or non-decreasing energy')
    if relaxed_minimum < 2.0 or maximum_force > 5000:
        raise ValueError(f'relaxed fixture fails geometric/force screen: min {relaxed_minimum:.4f} A; max force {maximum_force:.1f} kJ/mol/nm')
    if constraint_error > 1e-4:
        raise ValueError(f'relaxed fixture exceeds constraint tolerance: {constraint_error}')
    patch.coordinates = relaxed
    patch.save(str(crd), overwrite=True)
    saved = app.AmberInpcrdFile(str(crd))
    saved_positions = np.asarray(saved.positions.value_in_unit(unit.angstrom))
    saved_box = np.diag(np.asarray(saved.boxVectors.value_in_unit(unit.angstrom)))
    if saved_positions.shape != relaxed.shape or not np.allclose(saved_box, box, rtol=0, atol=1e-7):
        raise ValueError('serialized fixture has an invalid coordinate shape or cell')
    serialized_constraint_error = maximum_constraint_error(system, saved_positions, saved_box)
    if serialized_constraint_error > 1e-4:
        raise ValueError(f'serialized fixture exceeds constraint tolerance: {serialized_constraint_error}')
    result = {'schema_version': 1, 'status': 'prepared', 'kind': 'popc-engineering-smoke-patch',
              'source_topology_sha256': args.topology_sha256, 'source_coordinates_sha256': args.coordinates_sha256,
              'selection': 'source-cell lower x/y half; complete lipid and water molecules by P/O anchors',
              'source_lipid_indices_zero_based': lipid_groups, 'source_water_indices_zero_based': [i-128 for i in water_groups],
              'source_atom_indices_zero_based': keep, 'atoms': len(keep), 'lipids': len(lipid_groups),
              'waters': len(water_groups), 'leaflet_counts_by_source_phosphorus_z_median': leaflets,
              'cell_angstrom': box.tolist(), 'initial_minimum_inter_molecular_heavy_atom_distance_angstrom': minimum,
              'initial_closest_heavy_atoms_zero_based': closest,
              'relaxed_minimum_inter_molecular_heavy_atom_distance_angstrom': relaxed_minimum,
              'relaxed_closest_heavy_atoms_zero_based': relaxed_closest,
              'minimization': {'engine': 'OpenMM', 'version': mm.version.version, 'platform': 'CPU', 'threads': 1,
                               'method': 'PME fixed cell, hydrogen bond constraints and rigid water',
                               'cutoff_nm': 1.0, 'max_iterations': 1000, 'tolerance_kj_mol_nm': 10.0,
                               'duration_seconds': elapsed, 'initial_energy_kj_mol': energy_before,
                               'final_energy_kj_mol': energy_after, 'maximum_force_kj_mol_nm': maximum_force,
                               'water_constraints': water_constraints,
                               'maximum_relative_constraint_error': constraint_error,
                               'serialized_maximum_relative_constraint_error': serialized_constraint_error},
              'retained_nonbonded_exceptions': len(expected),
              'exception_max_parameter_difference': max_delta,
              'topology_sha256': sha(top), 'coordinates_sha256': sha(crd),
              'limitations': 'Cropped periodic boundaries are artificial; energy minimization is not equilibration or membrane validation.'}
    (args.output/'fixture.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k not in ('source_atom_indices_zero_based', 'source_water_indices_zero_based')}, indent=2))


if __name__ == '__main__':
    main()
