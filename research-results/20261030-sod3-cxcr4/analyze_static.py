#!/usr/bin/env python3
"""Measure deposited chain-A coordinates, not trajectories or simulations."""

import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read_atoms(path):
    raw = path.read_bytes()
    atoms = {}
    for line in raw.decode("ascii").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or line[21] != "A":
            continue
        if line[16] not in (" ", "A"):
            continue
        key = (line[17:20].strip(), int(line[22:26]), line[12:16].strip())
        if key in atoms:
            raise ValueError(f"duplicate atom for {key}")
        atoms[key] = tuple(float(line[i:i + 8]) for i in (30, 38, 46))
    return atoms, hashlib.sha256(raw).hexdigest()


def distance(atoms, left, right):
    return round(math.dist(atoms[left], atoms[right]), 3)


def calpha_radius(atoms, lower, upper):
    coords = [xyz for (_, residue, name), xyz in atoms.items() if name == "CA" and lower <= residue <= upper]
    if not coords:
        raise ValueError("no alpha carbons")
    center = [sum(coord[i] for coord in coords) / len(coords) for i in range(3)]
    radius = math.sqrt(sum(math.dist(coord, center) ** 2 for coord in coords) / len(coords))
    return {"atom_count": len(coords), "radius_of_gyration_angstrom": round(radius, 3)}


def main():
    sod, sod_hash = read_atoms(ROOT / "source/2jlp.pdb")
    cx, cx_hash = read_atoms(ROOT / "source/3odu.pdb")
    cu, zn = ("CU", 225, "CU"), ("ZN", 226, "ZN")
    metal_pairs = {
        "Cu-Zn": (cu, zn),
        "Cu-His96 ND1": (cu, ("HIS", 96, "ND1")),
        "Cu-His98 NE2": (cu, ("HIS", 98, "NE2")),
        "Cu-His163 NE2": (cu, ("HIS", 163, "NE2")),
        "Zn-His113 ND1": (zn, ("HIS", 113, "ND1")),
        "Zn-His121 ND1": (zn, ("HIS", 121, "ND1")),
        "Zn-His124 ND1": (zn, ("HIS", 124, "ND1")),
        "Zn-Asp127 OD1": (zn, ("ASP", 127, "OD1")),
    }
    results = {
        "scope": "Deposited single-coordinate static analysis. No trajectory, stress exposure, simulation, or function measured.",
        "units": "angstrom",
        "sod3": {
            "source": "2JLP chain A residues 38-205, copper alternate A",
            "sha256": sod_hash,
            "calpha": calpha_radius(sod, 38, 205),
            "metal_site_distances_angstrom": {name: distance(sod, *pair) for name, pair in metal_pairs.items()},
            "cys45_sg_cys190_sg_angstrom": distance(sod, ("CYS", 45, "SG"), ("CYS", 190, "SG")),
            "cys107_sg_cys189_sg_angstrom": distance(sod, ("CYS", 107, "SG"), ("CYS", 189, "SG")),
        },
        "cxcr4": {
            "source": "3ODU chain A deposited receptor residues 27-319; T4 lysozyme omitted, L125W retained",
            "sha256": cx_hash,
            "calpha": calpha_radius(cx, 2, 319),
            "ser229_c_to_lys230_n_angstrom": distance(cx, ("SER", 229, "C"), ("LYS", 230, "N")),
            "cys28_sg_cys274_sg_angstrom": distance(cx, ("CYS", 28, "SG"), ("CYS", 274, "SG")),
            "cys109_sg_cys186_sg_angstrom": distance(cx, ("CYS", 109, "SG"), ("CYS", 186, "SG")),
        },
    }
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
