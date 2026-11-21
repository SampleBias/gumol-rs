#!/usr/bin/env python3
"""Evaluate a PBE/def2-SVP gradient on a relaxed first-shell cluster."""

import argparse
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

from metal_cluster import read_geometry


def prepare_seed(path, target):
    """Use a bounded minimal-basis orbital optimization as an initial guess."""
    from pyscf import dft, gto
    cluster, coords, _ = read_geometry(path)
    mol = gto.Mole()
    mol.atom, mol.basis, mol.unit = list(zip(cluster.elements,coords)), "sto-3g", "Angstrom"
    mol.charge, mol.spin, mol.verbose = 2, cluster.unpaired, 4
    mol.max_memory, mol.stdout = 1700, sys.stderr
    mol.build()
    coarse = (dft.UKS(mol) if mol.spin else dft.RKS(mol)).density_fit(auxbasis="def2-universal-jfit")
    coarse.xc, coarse.grids.level = "pbe,pbe", 0
    coarse.with_df.build()
    solver = coarse.newton()
    solver.max_stepsize, solver.max_cycle = .07, 15
    solver.conv_tol, solver.conv_tol_grad = 1.e-6, 1.e-3
    with tempfile.TemporaryDirectory() as directory:
        solver.chkfile = str(Path(directory)/"coarse.chk")
        solver.kernel()
        # Build a new molecule to preserve the checkpoint molecule's basis.
        refined = gto.Mole()
        refined.atom, refined.basis, refined.unit = list(zip(cluster.elements,coords)), "def2-svp", "Angstrom"
        refined.charge, refined.spin, refined.verbose = 2, cluster.unpaired, 4
        refined.max_memory, refined.stdout = 2800, sys.stderr
        refined.build()
        shifted = dft_solver(refined)
        shifted.max_cycle, shifted.level_shift, shifted.chkfile = 9, .5, str(target)
        shifted.kernel(dm0=shifted.init_guess_by_chkfile(solver.chkfile,project=True))


def dft_solver(mol):
    from pyscf import dft
    solver = (dft.UKS(mol) if mol.spin else dft.RKS(mol)).density_fit(auxbasis="def2-universal-jfit")
    solver.xc, solver.grids.level = "pbe,pbe", 2
    solver.conv_tol, solver.conv_tol_grad, solver.max_cycle = 1.e-8, 3.e-5, 120
    return solver


def orbital_solution(path, seed=None, checkpoint=None):
    from pyscf import gto
    from pyscf.scf import chkfile

    model, coords, digest = read_geometry(path)
    mol = gto.Mole()
    mol.atom = list(zip(model.elements, coords))
    mol.basis, mol.unit, mol.charge, mol.spin = "def2-svp", "Angstrom", 2, model.unpaired
    mol.verbose, mol.stdout, mol.max_memory = 4, sys.stderr, 2800
    mol.build()
    scf = dft_solver(mol)
    if checkpoint is not None:
        scf.chkfile = str(checkpoint)
    guess = None
    if seed is not None:
        earlier, _ = chkfile.load_scf(str(seed))
        if (mol.nelec != earlier.nelec or not np.array_equal(mol.atom_charges(), earlier.atom_charges())
                or not gto.same_basis_set(mol,earlier)
                or not np.allclose(mol.atom_coords(), earlier.atom_coords(), rtol=0, atol=1.e-9)):
            raise ValueError("starting orbitals have a different geometry, basis or electron sector")
        guess = scf.init_guess_by_chkfile(str(seed),project=False)
        scf.level_shift = .12
        def taper(info):
            if info["cycle"] >= 2:
                scf.level_shift = 0.
        scf.callback = taper
    energy = scf.kernel(dm0=guess)
    if not scf.converged or not np.isfinite(energy):
        raise ValueError("DFT SCF did not converge")
    return model, digest, mol, scf, energy


def evaluate(path, seed=None):
    from pyscf import __version__
    model, digest, mol, scf, energy = orbital_solution(path, seed)
    grad = scf.nuc_grad_method()
    grad.grid_response = True
    grad.auxbasis_response = True
    g = grad.kernel()
    if not np.isfinite(g).all():
        raise ValueError("nonfinite DFT gradient")
    selected = ("225.CU", "226.ZN", "127.OD1", "127.OD2", "113.NE2")
    spin_squared = float(scf.spin_square()[0])
    net_spin = {}
    if mol.spin:
        dm = scf.make_rdm1()
        pop = np.diag((dm[0] - dm[1]) @ scf.get_ovlp())
        for elem, label, (_, _, first, end) in zip(model.elements, model.labels, mol.aoslice_by_atom()):
            if elem in ("Cu", "Zn"):
                net_spin[label] = float(pop[first:end].sum())
    return {"input_sha256": digest, "state": model.state, "water": model.water, "start": model.start,
            "initial_orbitals": "same-basis checkpoint; shift 0.12 Eh for first three cycles" if seed else "minao", "level_shift_Eh": scf.level_shift,
            "SCF_cycles": scf.cycles, "pyscf_version": __version__, "functional": scf.xc, "basis": mol.basis,
            "auxbasis": scf.with_df.auxbasis, "grid_level": scf.grids.level, "orbital_basis_functions": mol.nao,
            "alpha_beta_electrons": list(mol.nelec), "spin_squared": spin_squared,
            "metal_Mulliken_spin_populations": net_spin, "SCF_energy_Eh": float(energy),
            "max_abs_free_gradient_Eh_per_bohr": float(np.abs(g[model.movable]).max()),
            "gradient_Eh_per_bohr": g.tolist(), "selected_gradient_norms_Eh_per_bohr": {
                name: float(np.linalg.norm(g[model.labels.index(name)])) for name in selected}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("relaxation", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--seed", type=Path, help="PySCF orbitals for the same coordinates, charge and spin")
    mode.add_argument("--prepare-seed", type=Path, help="prepare a full-basis initial guess via a minimal-basis calculation")
    args = parser.parse_args()
    if args.prepare_seed:
        prepare_seed(args.relaxation,args.prepare_seed)
    else:
        print(json.dumps(evaluate(args.relaxation,args.seed),indent=2,allow_nan=False))
