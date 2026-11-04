#!/usr/bin/env python3
"""Measure selected SOD3 scaffold distances without validating the model."""

import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DERIVED = ROOT / "source" / "derived"
FILES = ["sod3-reference-scaffold.pdb", "sod3-C195S-scaffold.pdb",
         "sod3-N180A-R186A-control-scaffold.pdb"]
LIGANDS = {"CU-H96-ND1": ("CU", 96, "ND1"), "CU-H98-NE2": ("CU", 98, "NE2"),
           "CU-H163-NE2": ("CU", 163, "NE2"), "ZN-H113-ND1": ("ZN", 113, "ND1"),
           "ZN-H121-ND1": ("ZN", 121, "ND1"), "ZN-H124-ND1": ("ZN", 124, "ND1"),
           "ZN-D127-OD1": ("ZN", 127, "OD1")}


def distance(a, b):
    return math.dist(a, b)


def audit(path):
    data = path.read_bytes()
    atoms, metals = {}, {}
    for line in data.decode("ascii").splitlines():
        if line.startswith("ATOM  ") and line[21:22] == "A":
            key = (int(line[22:26]), line[12:16].strip())
            if key in atoms:
                raise ValueError(f"duplicate atom {key} in {path}")
            atoms[key] = tuple(float(line[i:i + 8]) for i in (30, 38, 46))
        elif line.startswith("HETATM"):
            element = line[76:78].strip().upper()
            if element in {"CU", "ZN"}:
                if element in metals:
                    raise ValueError(f"duplicate {element} in {path}")
                metals[element] = tuple(float(line[i:i + 8]) for i in (30, 38, 46))
    distances = {name: distance(metals[metal], atoms[(residue, atom)])
                 for name, (metal, residue, atom) in LIGANDS.items()}
    distances["CU-ZN"] = distance(metals["CU"], metals["ZN"])
    distances["C45-C190-SG"] = distance(atoms[(45, "SG")], atoms[(190, "SG")])
    distances["C107-C189-SG"] = distance(atoms[(107, "SG")], atoms[(189, "SG")])
    return {"file": str(path.relative_to(ROOT)), "sha256": hashlib.sha256(data).hexdigest(),
            "distances_angstrom": distances}


def main():
    print(json.dumps({"scope": "Static truncated scaffolds; distance checks do not validate a force field or activity",
                      "records": [audit(DERIVED / name) for name in FILES]}, indent=2))


if __name__ == "__main__":
    main()
