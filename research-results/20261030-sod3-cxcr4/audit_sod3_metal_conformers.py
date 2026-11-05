#!/usr/bin/env python3
"""Audit 2JLP copper alternates and ligand geometry without assigning bonds.

PDB chain residue numbers use the mature-protein numbering. Distances in a
crystal structure alone do not establish oxidation or protonation states.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path


EXPECTED_SHA256 = "d15a1c5109d4264fbbd644e12d9eb169a851b2b732d8ceb20b2ca86c94cdbd40"
LIGANDS = {
    "H96_ND1": (96, "HIS", "ND1"), "H96_NE2": (96, "HIS", "NE2"),
    "H98_ND1": (98, "HIS", "ND1"), "H98_NE2": (98, "HIS", "NE2"),
    "H113_ND1": (113, "HIS", "ND1"), "H113_NE2": (113, "HIS", "NE2"),
    "H121_ND1": (121, "HIS", "ND1"), "H121_NE2": (121, "HIS", "NE2"),
    "H124_ND1": (124, "HIS", "ND1"), "H124_NE2": (124, "HIS", "NE2"),
    "D127_OD1": (127, "ASP", "OD1"), "D127_OD2": (127, "ASP", "OD2"),
    "H163_ND1": (163, "HIS", "ND1"), "H163_NE2": (163, "HIS", "NE2"),
}


def atom(line):
    return {"record": line[:6].strip(), "name": line[12:16].strip(),
            "alt": line[16].strip(), "residue": line[17:20].strip(),
            "chain": line[21], "resid": int(line[22:26]), "icode": line[26].strip(),
            "xyz": tuple(float(line[i:i + 8]) for i in (30, 38, 46)),
            "occupancy": float(line[54:60]), "element": line[76:78].strip()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path)
    args = parser.parse_args()
    data = args.pdb.read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    if sha != EXPECTED_SHA256:
        raise ValueError(f"2JLP checksum mismatch: {sha}")
    atoms = [atom(line) for line in data.decode("ascii").splitlines()
             if line.startswith(("ATOM  ", "HETATM"))]
    records = []
    for chain in "ABCD":
        protein = [a for a in atoms if a["record"] == "ATOM" and a["chain"] == chain]
        ligands = {}
        for label, (resid, residue, name) in LIGANDS.items():
            found = [a for a in protein if a["resid"] == resid and a["residue"] == residue
                     and a["name"] == name and not a["icode"]]
            if len(found) != 1:
                raise ValueError(f"{chain} {label} has {len(found)} coordinate records")
            ligands[label] = found[0]
        metals = [a for a in atoms if a["record"] == "HETATM" and a["chain"] == chain]
        copper = [a for a in metals if a["residue"] == "CU" and a["name"] == "CU"]
        zinc = [a for a in metals if a["residue"] == "ZN" and a["name"] == "ZN"]
        if len(copper) != 2 or {a["alt"] for a in copper} != {"A", "B"} or len(zinc) != 1:
            raise ValueError(f"unexpected metal alternates in chain {chain}")
        zn = zinc[0]
        water = [a for a in atoms if a["record"] == "HETATM" and a["residue"] in {"HOH", "WAT"}
                 and a["element"] == "O"]
        for cu in sorted(copper, key=lambda a: a["alt"]):
            distance = lambda x, y: math.dist(x["xyz"], y["xyz"])
            nearest_water = sorted(((distance(cu, w), w) for w in water), key=lambda pair: pair[0])
            records.append({"chain": chain, "copper_alt": cu["alt"],
                            "copper_occupancy": cu["occupancy"],
                            "copper_zinc_distance_A": distance(cu, zn),
                            "copper_ligand_distances_A": {k: distance(cu, a) for k, a in ligands.items()},
                            "zinc_ligand_distances_A": {k: distance(zn, a) for k, a in ligands.items()},
                            "nearest_waters_to_copper": [
                                {"chain": w["chain"], "resid": w["resid"], "alt": w["alt"],
                                 "occupancy": w["occupancy"], "distance_A": d}
                                for d, w in nearest_water[:3]],
                            "ligand_altlocs": {k: a["alt"] for k, a in ligands.items() if a["alt"]}})
    print(json.dumps({"scope": "Deposited geometry only; no inferred oxidation state, bond, or force field",
                      "pdb_sha256": sha, "mature_to_uniprot_precursor_offset": 18,
                      "records": records}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
