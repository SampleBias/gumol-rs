"""Energy-lowering rigid-water corrections in the complete fixed-cell force field."""

import numpy as np
from openmm import unit
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation


def rigid_water_forces(positions, forces, box):
    """Orthogonal Cartesian projection onto translations and rotations of rigid triangles."""
    offsets = positions-positions[:, :1]
    offsets -= box*np.rint(offsets/box)
    offsets -= offsets.mean(axis=1, keepdims=True)
    products = np.einsum("nai,naj->nij", offsets, offsets)
    inertia = np.trace(products, axis1=1, axis2=2)[:,None,None]*np.eye(3)-products
    torque = np.cross(offsets, forces).sum(axis=1)
    rotation = np.linalg.solve(inertia, torque[:,:,None])[:,:,0]
    return forces.mean(axis=1, keepdims=True) + np.cross(rotation[:,None,:], offsets)


def relax_waters(context, positions, box, water_atoms, protocol, local_batch=False):
    """Linearize nearby projected forces, then verify each proposed pose in the full potential."""
    residue_limit = protocol["maximum_per_residue_tangent_force_rms_kj_mol_nm"]
    atom_limit = protocol["maximum_tangent_force_atom_norm_kj_mol_nm"]
    force_unit = unit.kilojoule_per_mole/unit.nanometer

    def evaluate(indices, coordinates):
        state = context.getState(energy=True, forces=True)
        forces = state.getForces(asNumpy=True).value_in_unit(force_unit)[indices]
        tangent = rigid_water_forces(coordinates[indices], forces, box)
        rms = np.sqrt(np.mean(tangent**2, axis=(1, 2)))/residue_limit
        atom_norm = np.linalg.norm(tangent, axis=2)/atom_limit
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        return energy, np.column_stack((rms, atom_norm)), forces, tangent

    initial_energy, scores, raw, tangent = evaluate(water_atoms, positions)
    peaks = scores.max(axis=1)
    initial_excess = float(np.sum(np.maximum(peaks-1, 0.)**2))
    if local_batch and initial_excess == 0:
        return {"water_count": 0, "initial_energy_kJ_mol": initial_energy}
    highest = np.argsort(peaks)[::-1][:20]
    highest = highest[peaks[highest] > .91]
    if not len(highest):
        return {"water_count": 0, "initial_energy_kJ_mol": initial_energy}

    oxygen = positions[water_atoms[:, 0]] % box
    tree = cKDTree(oxygen, boxsize=box)
    distances, neighbors = tree.query(oxygen[highest], k=4)
    mobile = np.unique(neighbors[distances < .38])
    shell = np.concatenate(tree.query_ball_point(oxygen[mobile], .56))
    # A distant, stationary outlier can set the lower bound of a global fit.
    # Each local fit targets its own shell and checks all waters on every trial.
    tracked = np.unique(shell) if local_batch else np.union1d(np.flatnonzero(peaks > .8), shell)
    indices = water_atoms[mobile]
    base = positions[indices].copy()
    offsets = base - base[:, :1]
    offsets -= box*np.rint(offsets/box)
    offsets -= offsets.mean(axis=1, keepdims=True)
    trial = positions.copy()
    radius = .003
    angular_length = .08

    def set_pose(parameters):
        displacement = radius*parameters.reshape(-1, 6)
        rotation = Rotation.from_rotvec(displacement[:, 3:]/angular_length).as_matrix()
        rotated = np.einsum("nij,naj->nai", rotation, offsets)
        trial[indices] = base + displacement[:, None, :3] + rotated - offsets
        context.setPositions(trial)

    size = len(indices)*6
    normalized = tangent[tracked]/residue_limit
    jacobian = np.empty((normalized.size, size))
    pose = np.zeros(size)
    difference = .04
    for i in range(size):
        pose[i] = difference
        set_pose(pose)
        _, _, _, probe = evaluate(water_atoms[tracked], trial)
        jacobian[:, i] = ((probe/residue_limit-normalized)/difference).ravel()
        pose[i] = 0.
    set_pose(pose)
    derivatives = jacobian.reshape(*normalized.shape, size)
    torque = np.cross(offsets, raw[mobile]).sum(axis=1)
    energy_slope = -radius*np.column_stack((raw[mobile].sum(axis=1), torque/angular_length)).ravel()

    # The slack permits an infeasible local linearization without relaxing the physical gate.
    def objective(variables):
        moves, slack = variables[:-1], variables[-1]
        return .5*np.dot(moves, moves)+1000*slack**2, np.r_[moves, 2000*slack]

    def predicted(variables):
        return normalized + (jacobian@variables[:-1]).reshape(normalized.shape)

    def force_bounds(variables):
        squares = (predicted(variables)**2).sum(axis=2)
        normalized_squares = np.column_stack((squares.mean(axis=1)/3, squares*(residue_limit/atom_limit)**2))
        return np.r_[((.91+variables[-1])**2-normalized_squares).ravel(), -.6-energy_slope@variables[:-1]]

    def bound_jacobian(variables):
        atom = 2*np.einsum("wai,waij->waj", predicted(variables), derivatives)
        rows = np.concatenate((atom.mean(axis=1)[:,None,:]/3, atom*(residue_limit/atom_limit)**2),
                              axis=1).reshape(-1, size)
        return np.vstack((np.column_stack((-rows, np.full(len(rows), 2*(.91+variables[-1])))), np.r_[-energy_slope, 0.]))

    fit = minimize(objective, np.r_[pose, max(0., peaks.max()-.91)], jac=True, method="SLSQP",
                   constraints={"type": "ineq", "fun": force_bounds, "jac": bound_jacobian},
                   bounds=[(-1., 1.)]*size + [(0., None)], options={"ftol": 1e-8, "maxiter": 100})
    if not np.isfinite(fit.x).all() or np.max(abs(fit.x[:-1])) > 1.+1e-8:
        raise ValueError("invalid rigid-water displacement")

    best, selected, trials = float(peaks.max()), 0., []
    excesses = []
    for fraction in (.03125, .0625, .125, .25, .5, .75, 1.):
        set_pose(fraction*fit.x[:-1])
        energy, scores, _, _ = evaluate(water_atoms, trial)
        score = float(scores[tracked].max()) if local_batch else float(scores.max())
        excess = float(np.sum(np.maximum(scores.max(axis=1)-1, 0.)**2))
        excesses.append(excess)
        trials.append([fraction, float(energy-initial_energy), score])
        if energy < initial_energy and score < best and (not local_batch or excess < initial_excess):
            best, selected = score, fraction
    if selected:
        set_pose(selected*fit.x[:-1])
    else:
        context.setPositions(positions)
    result = {"water_count": len(mobile), "high": len(highest), "tracked": len(tracked), "selected_fraction": selected,
            "initial_energy_kJ_mol": initial_energy,
            "starting_peak": float(peaks.max()), "predicted_slack": float(fit.x[-1]), "solver_message": str(fit.message),
            "fraction_energy_change_normalized_peak": trials, "mobile_amber_indices": (indices+1).tolist()}
    if local_batch:
        result.update(local_batch=True, starting_squared_water_excess=initial_excess, trial_squared_water_excess=excesses)
    return result
