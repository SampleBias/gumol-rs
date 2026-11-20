#!/usr/bin/env python3
"""Compare PBE and GFN2-xTB forces at identical zinc-subsite coordinates."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

from metal_cluster import BOHR_A, read_geometry
from relax_metal_cluster import ElectronicModel


def zinc_subsite(model, coords):
    """Preserve three complete Zn-coordinating rings and an acetate at Asp127."""
    if model.water:
        raise ValueError("the subsite comparison uses dry geometries")
    labels, elements, points = [], [], []
    for label, element, pos in zip(model.labels, model.elements, coords):
        residue, atom = label.split(".")
        if residue in {"113", "121", "124"}:
            join, removed, length = "CG", "CB", 1.08
            retained = {"CG", "ND1", "CD2", "HD2", "CE1", "HE1", "NE2", "HE2"}
        elif residue == "127":
            join, removed, length = "CB", "CH3", 1.09
            retained = {"CB", "HB2", "HB3", "CG", "OD1", "OD2"}
        elif label == "226.ZN":
            labels.append(label)
            elements.append(element)
            points.append(pos)
            continue
        else:
            continue
        if atom in retained:
            labels.append(label)
            elements.append(element)
            points.append(pos)
        if atom == join:
            direction = coords[model.labels.index(residue + "." + removed)] - pos
            points.append(pos + length * direction / np.linalg.norm(direction))
            labels.append(residue + ".Hcap")
            elements.append("H")
    # Zn(II), acetate(-1), and His113 imidazolate(-1) or neutral imidazole.
    return labels, elements, np.array(points), int(model.state == "reduced")


def evaluate(path):
    from pyscf import __version__, dft, gto

    model, coords, digest = read_geometry(path)
    labels, elements, points, charge = zinc_subsite(model, coords)
    mol = gto.Mole()
    mol.atom, mol.basis, mol.unit = list(zip(elements, points)), "def2-svp", "Angstrom"
    mol.charge, mol.spin, mol.verbose = charge, 0, 4
    mol.max_memory, mol.stdout = 1600, sys.stderr
    mol.build()
    solver = dft.RKS(mol).density_fit(auxbasis="def2-universal-jfit")
    solver.xc, solver.grids.level = "pbe,pbe", 2
    solver.conv_tol, solver.conv_tol_grad, solver.max_cycle = 1.e-8, 3.e-5, 75
    solver.level_shift = 0.4
    energy = solver.kernel()
    if not solver.converged:
        raise ValueError("zinc subsite SCF did not converge")
    grad = solver.nuc_grad_method()
    grad.grid_response = grad.auxbasis_response = True
    pbe_force = -grad.kernel()
    electronic = ElectronicModel(elements, points, charge, 0)
    xtb_energy, xtb_grad = electronic.evaluate(points/BOHR_A)
    idx = labels.index("226.ZN")
    radial = {}
    for atom in ("127.OD1", "127.OD2"):
        i = labels.index(atom)
        unit = points[i] - points[idx]
        unit /= np.linalg.norm(unit)
        radial[atom] = {name: float(np.dot(force[i], unit))
                        for name, force in (("PBE", pbe_force), ("GFN2-xTB", -xtb_grad))}
    if not np.isfinite([energy, xtb_energy]).all() or not np.isfinite([pbe_force, xtb_grad]).all():
        raise ValueError("nonfinite subsite force or energy")
    return {"parent_sha256": digest, "parent_state": model.state, "parent_start": model.start,
            "labels": labels, "elements": elements, "xyz_A": points.tolist(), "charge": charge,
            "spin": 0, "alpha_beta_electrons": list(mol.nelec), "pyscf_version": __version__,
            "method": "PBE/def2-SVP, DF-J def2-universal-jfit, grid level 2",
            "orbital_basis_functions": mol.nao, "SCF_cycles": solver.cycles,
            "SCF_energy_Eh": float(energy), "GFN2-xTB_energy_Eh": float(xtb_energy),
            "PBE_forces_Eh_per_bohr": pbe_force.tolist(), "GFN2-xTB_forces_Eh_per_bohr": (-xtb_grad).tolist(),
            "force_on_O_projected_away_from_Zn_Eh_per_bohr": radial}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("relaxation", type=Path)
    print(json.dumps(evaluate(parser.parse_args().relaxation), indent=2, allow_nan=False))
