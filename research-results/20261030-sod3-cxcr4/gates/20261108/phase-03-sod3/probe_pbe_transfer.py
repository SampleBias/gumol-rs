"""Matched full-site PBE and GFN2 metal forces for the reduced-site repair."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

from audit_sequence_panel import sha
from check_metal_dft import dft_solver
from fit_metal_springs import METALS
from inspect_site_environment import inspect
from metal_cluster import BOHR_A, DATA, read_geometry
from relax_metal_cluster import ElectronicModel


def geometry(case):
    wet = case in ("wet-reference", "wet-control")
    path = DATA/"results"/("reduced-wet-crystal.json" if wet else "reduced-dry-crystal.json")
    model, coords, digest = read_geometry(path)
    inputs = {path.name: digest}
    if case == "dry-zinc-displacement":
        path = DATA/"results/full-dft-reduced.json"
        reference = json.loads(path.read_bytes())
        if reference["input_sha256"] != digest:
            raise ValueError("dry PBE gradient has a different geometry")
        i = model.labels.index("226.ZN")
        direction = -np.array(reference["gradient_Eh_per_bohr"][i])
        coords[i] += .04 * direction / np.linalg.norm(direction)
        inputs[path.name] = sha(path.read_bytes())
    elif case == "wet-control":
        path = DATA/"environment/reduced-control-wet.json"
        record = json.loads(path.read_bytes())
        inspect(record)
        if record["labels"][:len(coords)] != list(model.labels):
            raise ValueError("control first-shell identities differ")
        coords = np.array(record["final_xyz_A"][:len(coords)])
        inputs[path.name] = sha(path.read_bytes())
    elif case not in ("wet-reference", "dry-reference"):
        raise ValueError("unknown geometry")
    return model, coords, inputs


def origin_guess(seed, mol, model, coords):
    from pyscf import gto, lo
    from pyscf.scf import chkfile
    from scipy.linalg import block_diag

    dry, original, _ = read_geometry(DATA/"results/reduced-dry-crystal.json")
    earlier, state = chkfile.load_scf(str(seed))
    if (earlier.nelec != (204,204) or earlier.basis != "def2-svp"
            or not np.allclose(earlier.atom_coords(unit="Angstrom"), original, rtol=0, atol=1.e-8)
            or earlier.ao_labels() != mol.ao_labels()[:earlier.nao]):
        raise ValueError("seed does not match the dry reference orbitals")
    reference = json.loads((DATA/"results/full-dft-reduced.json").read_bytes())
    if abs(float(state["e_tot"])-reference["SCF_energy_Eh"]) > 1.e-6:
        raise ValueError("seed has a different dry electronic energy")
    occupied = state["mo_coeff"][:, state["mo_occ"] == 2]
    if model.water:
        if model.labels[len(dry.labels):] != ("2128.O","2128.H1","2128.H2"):
            raise ValueError("unexpected additional fragment")
        water = gto.M(atom=list(zip(model.elements[-3:],coords[-3:])), basis=mol.basis,
                      charge=0, spin=0, verbose=0)
        solver = dft_solver(water)
        solver.kernel()
        if not solver.converged:
            raise ValueError("water fragment guess did not converge")
        occupied = block_diag(occupied, solver.mo_coeff[:,solver.mo_occ == 2])
    if occupied.shape != (mol.nao,mol.nelec[0]):
        raise ValueError("orbital count does not match reduced site")
    # Transport orbitals in atom-local AO order; restore orthonormality for the new geometry.
    occupied = lo.orth.vec_lowdin(occupied, mol.intor_symmetric("int1e_ovlp"))
    return 2 * occupied @ occupied.T


def evaluate(case, seed, checkpoint, restart=None, orbitals_only=False, grid_step=1.e-4):
    from pyscf import gto, __version__
    model, xyz, inputs = geometry(case)
    indices = [model.labels.index(label) for label in METALS]
    xtb = ElectronicModel(model.elements,xyz,2,0)
    _, gradient = xtb.evaluate(xyz/BOHR_A)
    gfn = -gradient[indices]

    mol = gto.Mole()
    mol.atom, mol.unit = list(zip(model.elements, xyz)), "Angstrom"
    mol.basis, mol.charge, mol.spin = "def2-svp", 2, 0
    mol.max_memory, mol.verbose, mol.stdout = 1700, 4, sys.stderr
    mol.build()
    solver = dft_solver(mol)
    if checkpoint:
        solver.chkfile = str(checkpoint)
    if restart:
        from pyscf.scf import chkfile
        earlier, state = chkfile.load_scf(str(restart))
        if (earlier.nelec != mol.nelec or earlier.ao_labels() != mol.ao_labels()
                or not gto.same_basis_set(earlier, mol)
                or not np.allclose(earlier.atom_coords(), mol.atom_coords(), rtol=0, atol=1.e-9)):
            raise ValueError("restart orbitals belong to a different electronic system")
        guess = solver.init_guess_by_chkfile(str(restart), project=False)
    else:
        guess = origin_guess(seed, mol, model, xyz)
    dry_replay = case == "dry-reference" and restart is not None and Path(seed).samefile(restart)
    if dry_replay:
        # The grid diagnostic compares derivatives of the original converged dry
        # density. Re-evaluate its energy and retain the checkpoint's orbitals.
        reference = json.loads((DATA/"results/full-dft-reduced.json").read_bytes())
        solver.mo_coeff, solver.mo_occ, solver.mo_energy = (state[k] for k in ("mo_coeff","mo_occ","mo_energy"))
        density = solver.make_rdm1()
        energy = solver.energy_tot(dm=density)
        if (abs(energy-reference["SCF_energy_Eh"]) > 1.e-7 or abs(energy-state["e_tot"]) > 1.e-7
                or abs(np.einsum("ij,ji->",density,solver.get_ovlp())-mol.nelectron)>1.e-7):
            raise ValueError("checkpoint density does not reproduce the archived dry electronic state")
        solver.e_tot = energy
        cycles = reference["SCF_cycles"]
    else:
        solver.level_shift = 0. if restart else .12
        def taper(info):
            if info["cycle"] >= 2:
                solver.level_shift = 0.
        solver.callback = taper
        energy = solver.kernel(dm0=guess)
        if not solver.converged:
            raise ValueError("new geometry PBE SCF did not converge")
        if restart and abs(energy-state["e_tot"])>1.e-6:
            raise ValueError("restart changed the stored electronic solution")
        cycles = solver.cycles
    if orbitals_only:
        return {"case":case, "converged":True, "SCF_energy_Eh":float(energy)}
    from metal_grid_response import metal_gradient
    pbe = -metal_gradient(solver, indices, grid_step)
    if pbe.shape != (2,3) or not np.isfinite(pbe).all() or not np.isfinite(energy):
        raise ValueError("invalid metal gradient")
    return {"case":case, "inputs_sha256":inputs, "seed_energy_Eh":float(seed_energy(seed)),
            "pyscf":__version__, "method":"PBE/def2-SVP, def2-universal-jfit, grid level 2",
            "grid_weight_difference_step_bohr":grid_step,
            "charge":2, "unpaired":0, "labels":model.labels, "coords_A":xyz.tolist(),
            "electronic_state_source":"archived converged dry density" if dry_replay else "new converged SCF",
            "metal_order":METALS, "SCF_cycles":cycles, "SCF_energy_Eh":float(energy),
            "PBE_force_Eh_per_bohr":pbe.tolist(), "GFN2_force_Eh_per_bohr":gfn.tolist(),
            "method_difference_Eh_per_bohr":np.linalg.norm(pbe-gfn,axis=1).tolist()}


def seed_energy(path):
    from pyscf.scf import chkfile
    return chkfile.load(str(path),"scf/e_tot")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",choices=("dry-reference","dry-zinc-displacement","wet-reference","wet-control"))
    parser.add_argument("dry_seed",type=Path)
    parser.add_argument("--checkpoint",type=Path)
    parser.add_argument("--grid-step", type=float, default=1.e-4, help="central grid-weight difference in bohr; zero selects full analytic weights")
    parser.add_argument("--restart", type=Path, help="restart SCF from a converged checkpoint at this geometry")
    parser.add_argument("--orbitals-only", action="store_true", help="save converged SCF checkpoint without a gradient")
    args = parser.parse_args()
    if args.orbitals_only and not args.checkpoint:
        parser.error("--orbitals-only requires --checkpoint")
    print(json.dumps(evaluate(args.case,args.dry_seed,args.checkpoint,args.restart,args.orbitals_only,args.grid_step),indent=2,allow_nan=False))
