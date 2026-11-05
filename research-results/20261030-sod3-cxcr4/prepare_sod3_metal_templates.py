#!/usr/bin/env python3
"""Extract two uncapped, unparameterized SOD3 metal-site coordinate templates.

These are visual/QM-cluster starting records, NOT simulation or QM-ready input.
They contain neither hydrogens nor capping groups and make no redox assignment.
"""

import argparse
import hashlib
import json
from pathlib import Path

from audit_sod3_metal_conformers import EXPECTED_SHA256, LIGANDS, atom


def digest(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path)
    parser.add_argument("output_dir", type=Path, help="new directory; files must not already exist")
    args = parser.parse_args()
    data = args.pdb.read_bytes()
    if digest(data) != EXPECTED_SHA256:
        raise ValueError("input is not the checksum-verified 2JLP PDB")
    entries = [(line, atom(line)) for line in data.decode("ascii").splitlines()
               if line.startswith(("ATOM  ", "HETATM"))]
    residues = {value[0] for value in LIGANDS.values()}
    selected = [(line, value) for line, value in entries
                if value["record"] == "ATOM" and value["chain"] == "A"
                and value["resid"] in residues and not value["icode"]]
    if {value["resid"] for _, value in selected} != residues:
        raise ValueError("not all expected site residues are present")
    if any(value["alt"] for _, value in selected):
        raise ValueError("unexpected alternate protein atoms require explicit selection")
    zinc = [(line, value) for line, value in entries
            if value["chain"] == "A" and value["residue"] == "ZN" and value["name"] == "ZN"]
    water = [(line, value) for line, value in entries
             if value["chain"] == "A" and value["residue"] == "HOH"
             and value["resid"] == 2128 and value["name"] == "O"]
    if len(zinc) != 1 or len(water) != 1:
        raise ValueError("expected exactly one zinc and one deposited water oxygen")
    outputs = [args.output_dir / f"2jlp-chainA-cu{alt}-uncapped.pdb" for alt in ("A", "B")]
    if args.output_dir.exists() and any(path.exists() for path in outputs):
        raise FileExistsError("a template already exists; choose a new output directory")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    records = []
    for alt, output in zip(("A", "B"), outputs):
        copper = [(line, value) for line, value in entries
                  if value["chain"] == "A" and value["residue"] == "CU"
                  and value["name"] == "CU" and value["alt"] == alt]
        if len(copper) != 1:
            raise ValueError(f"expected one copper alternate {alt}")
        # Remove the alternate-location marker only for the chosen copper.
        cu_line = copper[0][0][:16] + " " + copper[0][0][17:]
        lines = ["REMARK UNPARAMETERIZED UNCAPPED GEOMETRY; NOT A SIMULATION OR QM INPUT"]
        lines += [line for line, _ in selected]
        lines += ["TER", cu_line, zinc[0][0], water[0][0], "END"]
        encoded = ("\n".join(lines) + "\n").encode("ascii")
        with output.open("xb") as handle:
            handle.write(encoded)
        records.append({"file": str(output), "sha256": digest(encoded),
                        "copper_alt_in_source": alt, "copper_occupancy_in_source": copper[0][1]["occupancy"],
                        "chain": "A", "mature_residues": sorted(residues),
                        "water_residue": 2128, "water_is_not_assigned_as_ligand": True,
                        "atom_count": len(selected) + 3})
    print(json.dumps({"scope": "coordinate templates only; no charge, spin, caps or force field",
                      "source_sha256": digest(data), "records": records}, indent=2))


if __name__ == "__main__":
    main()
