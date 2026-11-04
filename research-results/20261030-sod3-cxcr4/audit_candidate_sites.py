#!/usr/bin/env python3
"""Check proposed SOD3 sites in the recorded, unmodified 2JLP PDB file.

This checks source identity and site coverage; it does not prepare or validate
a simulation model. Supply the original PDB as the only argument.
"""

import argparse
import hashlib
import json
from pathlib import Path


EXPECTED_SHA256 = "d15a1c5109d4264fbbd644e12d9eb169a851b2b732d8ceb20b2ca86c94cdbd40"
EXPECTED_RESIDUES = {40: "THR", 45: "CYS", 180: "ASN", 186: "ARG", 195: "CYS"}


def audit(path):
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != EXPECTED_SHA256:
        raise ValueError(f"unexpected 2JLP SHA-256: {digest}")
    residues = {}
    for line in data.decode("ascii").splitlines():
        if line.startswith("ATOM  ") and line[21:22] == "A":
            position = int(line[22:26])
            if line[26:27] != " ":
                raise ValueError(f"unexpected insertion code at {position}")
            name = line[17:20].strip()
            if position in residues and residues[position] != name:
                raise ValueError(f"conflicting residue names at {position}")
            residues[position] = name
    for position, expected in EXPECTED_RESIDUES.items():
        if residues.get(position) != expected:
            raise ValueError(f"expected {expected} at {position}, got {residues.get(position)}")
    if 213 in residues:
        raise ValueError("expected mature residue 213 to lack deposited coordinates")
    return {
        "source": str(path),
        "sha256": digest,
        "chain": "A",
        "numbering": "2JLP mature; P08294 precursor position is mature position + 18",
        "sites": [
            {"mature": position, "precursor": position + 18, "deposited": residues.get(position)}
            for position in (40, 45, 180, 186, 195, 213)
        ],
        "scope": "source coordinates only; not a prepared or validated topology",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.pdb), indent=2))
