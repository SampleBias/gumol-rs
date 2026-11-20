#!/usr/bin/env python3
"""Build methyl-capped Asn180/Arg186 and Ala180/Ala186 fragments from the intact panel."""

import json

import numpy as np

from audit_sequence_panel import sha
from build_common_core import residues, xyz
from build_intact_panel import PANEL
from build_model_targets import ROLES

FRAGMENTS = {"ASN": ("CCC(=O)N", ("CA", "CB", "CG", "OD1", "ND2")),
             "ARG": ("CCCCNC(=[NH2+])N", ("CA", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2")),
             "ALA": ("CC", ("CA", "CB"))}


def fragment(i, atoms):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Geometry import Point3D

    residue = atoms["CA"][17:20]
    smiles, names = FRAGMENTS[residue]
    mol = Chem.MolFromSmiles(smiles)
    conformer = Chem.Conformer(len(names))
    for j, name in enumerate(names):
        conformer.SetAtomPosition(j, Point3D(*xyz(atoms[name])))
    mol.AddConformer(conformer)
    mol = Chem.AddHs(mol, addCoords=True)
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    ff = AllChem.MMFFGetMoleculeForceField(mol, props)
    for j in range(len(names)):
        ff.AddFixedPoint(j)
    if ff.Minimize(maxIts=2000, forceTol=1.e-5):
        raise ValueError(f"hydrogen placement did not converge on {i}")
    coords = mol.GetConformer().GetPositions()
    if not np.array_equal(coords[:len(names)], [xyz(atoms[n]) for n in names]):
        raise ValueError("source heavy atom moved")
    labels = [f"{i}.{n}" for n in names]
    for a in mol.GetAtoms():
        if a.GetSymbol() == "H":
            parent = a.GetNeighbors()[0]
            labels.append(f"{i}.H{a.GetIdx()}_{names[parent.GetIdx()]}")
    return {"labels": labels, "residue": residue, "elements": [a.GetSymbol() for a in mol.GetAtoms()],
            "coords_A": coords.round(7).tolist(), "formal_charge": Chem.GetFormalCharge(mol)}


def build():
    from rdkit import __version__

    groups, panel = {}, {}
    for name, role in ROLES.items():
        data = (PANEL / f"{name}.pdb").read_bytes()
        chain = residues(data.decode("ascii"))["A"]
        environment = "control" if role == "unranked_control" else "reference"
        fragments = [fragment(i, chain[i]) for i in (180, 186)]
        if environment in groups and groups[environment] != fragments:
            raise ValueError(f"second-shell geometries differ for {name}")
        groups[environment] = fragments
        panel[name] = {"sha256": sha(data), "environment": environment}
    return {"rdkit": __version__, "chain": "A", "panel": panel, "fragments": groups}


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, allow_nan=False))
