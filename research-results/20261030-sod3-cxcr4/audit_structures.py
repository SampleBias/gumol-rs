#!/usr/bin/env python3
"""Audit deposited coordinates; this does not prepare simulation topologies."""

import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def audit(filename, start, end):
    path = ROOT / "source" / filename
    data = path.read_bytes()
    residues = {}
    metals = []
    mutations = []
    for line in data.decode("ascii").splitlines():
        if line.startswith("SEQADV") and line[16:17] == "A" and "ENGINEERED MUTATION" in line:
            mutations.append(line.rstrip())
        if line.startswith("HETATM") and line[21:22] == "A" and line[76:78].strip() in {"CU", "ZN"}:
            metals.append({"atom": line[12:16].strip(), "alternate": line[16:17].strip(), "occupancy": float(line[54:60])})
        if not line.startswith("ATOM  ") or line[21:22] != "A":
            continue
        number = int(line[22:26])
        if not start <= number <= end:
            continue
        res = residues.setdefault(number, {"name": line[17:20].strip(), "atoms": {}})
        if line[16:17] in (" ", "A"):
            res["atoms"][line[12:16].strip()] = [float(line[i:i + 8]) for i in (30, 38, 46)]

    missing = [number for number in range(start, end + 1) if number not in residues]
    result = {
        "file": str(path.relative_to(ROOT)),
        "sha256": hashlib.sha256(data).hexdigest(),
        "chain": "A",
        "requested_residues": [start, end],
        "observed_residue_count": len(residues),
        "missing_residue_numbers": missing,
        "metal_atoms": metals,
        "engineered_mutations": mutations,
    }
    if filename == "3odu.pdb":
        c = residues[229]["atoms"]["C"]
        n = residues[230]["atoms"]["N"]
        result["residues_229_C_to_230_N_angstrom"] = math.dist(c, n)
        result["note"] = "T4 lysozyme and linkers occur between receptor residues 229 and 230 in the deposited construct; remove them only with an explicitly modeled gap."
    return result


if __name__ == "__main__":
    print(json.dumps({"sod3": audit("2jlp.pdb", 38, 205), "cxcr4": audit("3odu.pdb", 2, 319)}, indent=2))
