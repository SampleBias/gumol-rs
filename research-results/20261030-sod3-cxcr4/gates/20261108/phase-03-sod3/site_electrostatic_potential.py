#!/usr/bin/env python3
"""Evaluate the reduced-site molecular electrostatic potential on two surface grids."""

import argparse
import json
from pathlib import Path

import numpy as np

from check_metal_dft import orbital_solution
from metal_cluster import BOHR_A, DATA

RADII = {"H":1.20,"C":1.70,"N":1.55,"O":1.52,"Zn":1.40,"Cu":1.40}


def surfaces(points, elements, phase):
    radii = np.array([RADII[e] for e in elements])
    i = np.arange(64)
    z = 1-2*(i+.5)/len(i)
    phi = i*np.pi*(3-np.sqrt(5))+phase
    directions = np.column_stack((np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z))
    shells = []
    for scale in (1.4,1.6,1.8):
        for center, radius in zip(points,radii):
            sphere = center+scale*radius*directions
            distances = np.linalg.norm(sphere[:,None,:]-points[None,:,:],axis=2)
            shells.extend(sphere[np.all(distances>=scale*radii-1.e-8,axis=1)])
    return np.array(shells)


def molecular_esp(mol, dm, points_bohr):
    from pyscf import df, gto, lib
    packed = lib.pack_tril(dm+dm.T)
    packed[np.cumsum(np.arange(1,mol.nao+1))-1] *= .5
    potential = []
    centers = mol.atom_coords()
    for i in range(0,len(points_bohr),24):
        x = points_bohr[i:i+24]
        ints = df.incore.aux_e2(mol,gto.fakemol_for_charges(x),intor="int3c2e",aosym="s2ij")
        nuclear = (1/np.linalg.norm(x[:,None,:]-centers,axis=2)) @ mol.atom_charges()
        potential.extend(nuclear-packed @ ints)
    return np.array(potential)


def calculate(seed, checkpoint, output):
    source = DATA/"results/reduced-dry-crystal.json"
    model, digest, mol, solver, energy = orbital_solution(source,seed,checkpoint)
    reference = json.loads((DATA/"results/full-dft-reduced.json").read_bytes())
    if reference["input_sha256"]!=digest or abs(energy-reference["SCF_energy_Eh"])>1.e-6:
        raise ValueError("orbitals did not reproduce the pinned reduced-state energy")
    xyz = mol.atom_coords(unit="Angstrom")
    train = surfaces(xyz,model.elements,0.)
    holdout = surfaces(xyz,model.elements,1.19)
    dm = solver.make_rdm1()
    target = molecular_esp(mol,dm,train/BOHR_A)
    check = molecular_esp(mol,dm,holdout/BOHR_A)
    # An independent one-electron integral at selected points checks charge sign and packing.
    for point, value in zip(holdout[::211],check[::211]):
        p = point/BOHR_A
        with mol.with_rinv_origin(p):
            direct = sum(mol.atom_charges()/np.linalg.norm(p-mol.atom_coords(),axis=1))-np.sum(dm*mol.intor("int1e_rinv"))
        if abs(direct-value)>1.e-8:
            raise ValueError("direct Coulomb integral disagrees with the ESP grid")
    np.savez_compressed(output,geometry_sha256=digest,energy_Eh=energy,train_A=train,
                        train_Eh_per_e=target,holdout_A=holdout,holdout_Eh_per_e=check)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--seed",type=Path)
    parser.add_argument("--checkpoint",type=Path)
    args=parser.parse_args()
    calculate(args.seed,args.checkpoint,args.output)
