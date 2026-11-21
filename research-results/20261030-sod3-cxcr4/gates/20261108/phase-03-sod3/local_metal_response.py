"""Bounded local potential from a metal force and one displaced force observation."""

import numpy as np

from fit_metal_springs import DONORS, METALS
from metal_cluster import BOHR_A


def local_coordinates(labels, xyz):
    """Return six metal coordinates (bohr) and the laboratory-to-donor rotation."""
    xyz = np.asarray(xyz)/BOHR_A
    coordinates = []
    rotation = np.zeros((6, 6))
    for i, metal in enumerate(METALS):
        donors = [a for m, a in DONORS if m == metal and not a.startswith("127.")]
        donor_xyz = xyz[[labels.index(a) for a in donors]]
        axis = donor_xyz[1] - donor_xyz[0]
        normal = np.cross(axis, donor_xyz[2] - donor_xyz[0])
        if min(np.linalg.norm(axis), np.linalg.norm(normal)) < 1.e-8:
            raise ValueError("collinear or coincident donor atoms")
        axis /= np.linalg.norm(axis)
        normal /= np.linalg.norm(normal)
        frame = np.stack((axis, np.cross(normal, axis), normal))
        coordinates.extend(frame @ (xyz[labels.index(metal)] - donor_xyz.mean(axis=0)))
        rotation[3*i:3*i+3, 3*i:3*i+3] = frame
    return np.array(coordinates), rotation


def fit_response(origin, shifted, first_force, displaced_force):
    """Fit local-force residuals. The Gaussian width is one bohr."""
    x = shifted-origin
    squared = x @ x
    if not 0 < squared < 1:
        raise ValueError("calibration displacement must be between zero and one bohr")
    # Solve for H*x at the second observation, including the envelope derivative.
    rhs = first_force - (first_force @ x)*x - displaced_force/np.exp(-.5*squared)
    hx = np.linalg.solve(np.eye(6)-.5*np.outer(x, x), rhs)
    hessian = ((np.outer(hx, x) + np.outer(x, hx))/squared
               - (hx @ x)*np.outer(x, x)/squared**2)
    return {"origin_bohr":origin.tolist(), "origin_force_Eh_per_bohr":first_force.tolist(),
            "local_hessian_Eh_per_bohr2":hessian.tolist(), "gaussian_width_bohr":1.}


def energy_force(response, coordinates):
    x = coordinates-np.asarray(response["origin_bohr"])
    hessian = np.asarray(response["local_hessian_Eh_per_bohr2"])
    force0 = np.asarray(response["origin_force_Eh_per_bohr"])
    width = response["gaussian_width_bohr"]
    polynomial = -force0 @ x + .5*x @ hessian @ x
    envelope = np.exp(-.5*(x @ x)/width**2)
    return envelope*polynomial, envelope*(force0 - hessian @ x + polynomial*x/width**2)
