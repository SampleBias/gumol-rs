"""Coupled fixed-cell corrections for unconstrained atoms and nearby rigid waters."""

import numpy as np
from openmm import unit
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from hydration_relaxation import rigid_water_forces


def relax_hydrated_atoms(context, q, box, water, pairs, residues, protocol, iterations=100):
    atom_limit = protocol["maximum_tangent_force_atom_norm_kj_mol_nm"]
    residue_limit = protocol["maximum_per_residue_tangent_force_rms_kj_mol_nm"]
    force_unit = unit.kilojoule_per_mole / unit.nanometer

    def state():
        snapshot = context.getState(energy=True, forces=True)
        return (snapshot.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
                snapshot.getForces(asNumpy=True).value_in_unit(force_unit))

    initial_energy, raw = state()
    free = np.ones(len(q), dtype=bool)
    free[pairs.ravel()] = False
    # For a monatomic ion the residue RMS limit is often the stricter limit.
    caps = np.where(np.bincount(residues)[residues] == 1, min(atom_limit, np.sqrt(3)*residue_limit), atom_limit)
    free_scores = np.linalg.norm(raw, axis=1)/caps
    candidates = np.flatnonzero(free & (free_scores > .9))
    worst = candidates[np.argsort(free_scores[candidates])[-8:]]
    mobile_atoms = np.flatnonzero(free & np.isin(residues, residues[worst]))
    watched_atoms = np.union1d(mobile_atoms, np.flatnonzero(free & (free_scores > .8)))
    tangent = rigid_water_forces(q[water], raw[water], box)
    water_scores = np.maximum(np.sqrt(np.mean(tangent**2, axis=(1, 2)))/residue_limit,
                              np.linalg.norm(tangent, axis=2).max(axis=1)/atom_limit)
    hot = np.flatnonzero(water_scores > .98)
    hot = hot[np.argsort(water_scores[hot])[-8:]]
    centers = np.r_[water[hot, 0], worst]
    result = {"initial_energy_kJ_mol": float(initial_energy), "selected_fraction": 0.}
    if not len(centers):
        return result
    tree = cKDTree(q[water[:, 0]] % box, boxsize=box)
    distance, neighbors = tree.query(q[centers] % box, k=4)
    mobile_water = np.unique(neighbors[distance < .38])
    shell = tree.query_ball_point(q[centers] % box, .65)
    watched_water = np.union1d(np.flatnonzero(water_scores > .8), np.concatenate(shell).astype(int))
    mobile_water_atoms = water[mobile_water]
    offsets = q[mobile_water_atoms] - q[mobile_water_atoms][:, :1]
    offsets -= box*np.rint(offsets/box)
    offsets -= offsets.mean(axis=1, keepdims=True)
    trial = q.copy()
    water_dofs = len(mobile_water)*6
    size = water_dofs + 3*len(mobile_atoms)
    radius, lever = .003, .08

    # Each water has three translation and three rotation coordinates.
    def set_pose(x):
        if len(mobile_water_atoms):
            move = radius*x[:water_dofs].reshape(-1, 6)
            rotation = Rotation.from_rotvec(move[:, 3:]/lever).as_matrix()
            trial[mobile_water_atoms] = q[mobile_water_atoms] + move[:, None, :3] + (np.einsum("nij,naj->nai", rotation, offsets) - offsets)
        trial[mobile_atoms] = q[mobile_atoms] + radius*x[water_dofs:].reshape(-1, 3)
        context.setPositions(trial)

    tracked_water_atoms = water[watched_water]
    water_rows = 3*len(tracked_water_atoms)
    def normalized(forces):
        projected = rigid_water_forces(trial[tracked_water_atoms], forces[tracked_water_atoms], box)/residue_limit
        return np.vstack((projected.reshape(-1, 3), forces[watched_atoms]/caps[watched_atoms, None]))

    weights = np.r_[np.full(water_rows, (residue_limit/atom_limit)**2), np.ones(len(watched_atoms))]
    def bounds_squared(vectors):
        squared = np.sum(vectors*vectors, axis=1)
        return np.r_[squared*weights, squared[:water_rows].reshape(-1, 3).mean(axis=1)/3]

    # Linearize both the water and free-atom residuals about the same starting pose.
    initial = normalized(raw)
    baseline = float(np.sqrt(bounds_squared(initial).max()))
    x = np.zeros(size)
    jac = np.empty((*initial.shape, size))
    for i in range(size):
        x[i] = .04
        set_pose(x)
        _, probe = state()
        jac[:, :, i] = (normalized(probe)-initial)/x[i]
        x[i] = 0.
    torque = np.cross(offsets, raw[mobile_water_atoms]).sum(axis=1)
    slope = -radius*np.r_[np.column_stack((raw[mobile_water_atoms].sum(axis=1), torque/lever)).ravel(), raw[mobile_atoms].ravel()]
    design = jac.reshape(-1, size)

    def predicted(v):
        return initial + (design @ v[:-1]).reshape(initial.shape)

    def constraints(v):
        return np.r_[(.94+v[-1])**2-bounds_squared(predicted(v)), -.02-slope@v[:-1]]

    def derivatives(v):
        squared_derivatives = 2*np.einsum("ai,aij->aj", predicted(v), jac)
        rows = np.vstack((squared_derivatives*weights[:, None], squared_derivatives[:water_rows].reshape(-1, 3, size).mean(axis=1)/3))
        return np.vstack((np.column_stack((-rows, np.full(len(rows), 2*(.94+v[-1])))), np.r_[-slope, 0.]))

    def objective(v):
        return .5*(v[:-1]@v[:-1]) + 1000*v[-1]**2, np.r_[v[:-1], 2000*v[-1]]

    fit = minimize(objective, np.r_[x, max(0., baseline-.94)], jac=True, method="SLSQP",
                   bounds=[(-1., 1.)]*size+[(0., None)],
                   constraints={"type":"ineq", "fun":constraints, "jac":derivatives},
                   options={"ftol":1e-8, "maxiter":iterations})
    if not np.isfinite(fit.x).all() or np.max(abs(fit.x[:-1])) > 1.00000001:
        raise ValueError("invalid hydrated-atom correction")
    # Evaluate the actual force field for every proposed fraction.
    best = baseline
    trials = []
    for fraction in (.03125, .0625, .125, .25, .5, .75, 1.):
        set_pose(fraction*fit.x[:-1])
        energy, force = state()
        score = float(np.sqrt(bounds_squared(normalized(force)).max()))
        trials.append([fraction, float(energy-initial_energy), score])
        if energy < initial_energy and score < best:
            best, result["selected_fraction"] = score, fraction
    if result["selected_fraction"]:
        set_pose(result["selected_fraction"]*fit.x[:-1])
    else:
        context.setPositions(q)
    result.update(mobile_amber_atoms=(mobile_atoms+1).tolist(), mobile_waters=(mobile_water_atoms+1).tolist(),
                  starting_peak=baseline, solver_iterations=int(fit.nit), solver_max_iterations=iterations,
                  solver_message=str(fit.message), trials=trials)
    return result
