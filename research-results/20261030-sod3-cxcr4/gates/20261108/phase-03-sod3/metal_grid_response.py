"""Evaluate the quadrature-weight part of a PySCF gradient for selected nuclei."""

import numpy as np


def selected_grid_response(grids, indices, step):
    """Differentiate Becke weights with the atom-centered grids moving with each nucleus."""
    mol = grids.mol
    atomic = grids.gen_atomic_grids(mol, grids.atom_grid, grids.radi_method, grids.level, grids.prune)

    def partition(molecule):
        return grids.get_partition(molecule, atomic, grids.radii_adjust, grids.atomic_radii,
                                   grids.becke_scheme, concat=False)

    centers = mol.atom_coords()
    coordinates, weights = partition(mol)
    derivatives = [np.empty((len(indices), 3, len(w))) for w in weights]
    for i, atom in enumerate(indices):
        for dim in range(3):
            delta = np.zeros_like(centers)
            delta[atom, dim] = step
            plus = partition(mol.set_geom_(centers+delta, unit="Bohr", inplace=False))[1]
            minus = partition(mol.set_geom_(centers-delta, unit="Bohr", inplace=False))[1]
            for d, p, m in zip(derivatives, plus, minus, strict=True):
                d[i, dim] = (p-m)/(2*step)
    for xyz, weight, selected in zip(coordinates, weights, derivatives, strict=True):
        response = np.zeros((mol.natm, 3, len(weight)))
        response[indices] = selected
        yield xyz, weight, response


def metal_gradient(solver, indices, step=1.e-4):
    from pyscf import lib
    from pyscf.grad import rks

    gradient = solver.nuc_grad_method()
    gradient.grid_response = gradient.auxbasis_response = True
    if step == 0:
        return gradient.kernel(atmlst=indices)
    if step < 0 or solver.mol.spin or solver.xc != "pbe,pbe":
        raise ValueError("expected a positive grid step and closed-shell PBE")
    # PySCF retains its nuclear, AO, DF auxiliary-basis and grid-coordinate
    # derivatives. Only the requested derivatives of the quadrature weights differ.
    with lib.temporary_env(rks, grids_response_cc=lambda grids: selected_grid_response(grids, indices, step)):
        return gradient.kernel(atmlst=indices)
