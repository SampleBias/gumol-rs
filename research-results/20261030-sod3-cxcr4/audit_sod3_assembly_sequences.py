#!/usr/bin/env python3
"""Audit observed residues in all 2JLP chains against the pinned SOD3 sequence.

This inspects source coordinates only; it does not build or validate a model.
"""

import argparse
import hashlib
import json
from pathlib import Path


PDB_HASH = "d15a1c5109d4264fbbd644e12d9eb169a851b2b732d8ceb20b2ca86c94cdbd40"
FASTA_HASH = "17ba3c1db7e6521d9bbb03fc8e3b58e2af5e519a0821708133461d2108256610"
AA = dict(zip("ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
              "ACDEFGHIKLMNPQRSTVWY"))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def audit(pdb, fasta):
    pdb_data, fasta_data = pdb.read_bytes(), fasta.read_bytes()
    if digest(pdb_data) != PDB_HASH or digest(fasta_data) != FASTA_HASH:
        raise ValueError("source checksum mismatch")
    lines = fasta_data.decode("ascii").splitlines()
    if not lines[0].startswith(">sp|P08294|"):
        raise ValueError("unexpected FASTA identity")
    sequence = "".join(lines[1:])
    if len(sequence) != 240 or any(aa not in AA.values() for aa in sequence):
        raise ValueError("unexpected SOD3 reference sequence")
    chains = {chain: {} for chain in "ABCD"}
    for line in pdb_data.decode("ascii").splitlines():
        if not line.startswith("ATOM  "):
            continue
        chain = line[21:22]
        if chain not in chains or line[26:27] != " ":
            raise ValueError("unexpected chain or insertion code")
        residue = int(line[22:26])
        name = line[17:20]
        if not 1 <= residue <= 222 or name not in AA:
            raise ValueError(f"unexpected residue {chain}:{residue} {name}")
        previous = chains[chain].setdefault(residue, AA[name])
        if previous != AA[name]:
            raise ValueError(f"conflicting identities at {chain}:{residue}")
    result = {}
    for chain, residues in chains.items():
        if not residues:
            raise ValueError(f"chain {chain} has no observed residues")
        result[chain] = {
            "observed_residues": len(residues),
            "missing_mature_positions": [n for n in range(1, 223) if n not in residues],
            "mismatches": [
                {"mature_position": n, "precursor_position": n + 18,
                 "deposited": aa, "reference": sequence[n + 17]}
                for n, aa in sorted(residues.items()) if aa != sequence[n + 17]
            ],
        }
    return {"scope": "Observed source residues only; not a prepared assembly or topology",
            "pdb_sha256": digest(pdb_data), "fasta_sha256": digest(fasta_data),
            "mapping": "2JLP mature residue + 18 = P08294 precursor residue", "chains": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdb", type=Path)
    parser.add_argument("fasta", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.pdb, args.fasta), indent=2))


if __name__ == "__main__":
    main()
