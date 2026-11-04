#!/usr/bin/env python3
"""Build sequence-only candidate records and audit deposited reference sites.

Input FASTA and PDB files are public source inputs under source/. The output is
not a structural model, parameterized topology, or simulation input.
"""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "source"
AA = dict(zip(
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
    "ACDEFGHIKLMNPQRSTVWY",
))
EXPECTED_PDB = {
    "2jlp.pdb": "d15a1c5109d4264fbbd644e12d9eb169a851b2b732d8ceb20b2ca86c94cdbd40",
    "3odu.pdb": "398ddce7a1f7dbe35df064f1b38e70686ba74e30c663bc718fad4cfae24f78f1",
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fasta(name, accession, length):
    data = (SOURCE / name).read_bytes()
    lines = data.decode("ascii").splitlines()
    if not lines or not lines[0].startswith(f">sp|{accession}|"):
        raise ValueError(f"unexpected FASTA header for {accession}")
    sequence = "".join(lines[1:]).strip()
    if len(sequence) != length or set(sequence) - set(AA.values()):
        raise ValueError(f"unexpected sequence length or amino acids for {accession}")
    return sequence, {"header": lines[0], "file_sha256": digest(data), "sequence_sha256": digest(sequence.encode())}


def mutate(sequence, changes):
    result = list(sequence)
    for position, original, replacement in changes:
        if result[position - 1] != original:
            raise ValueError(f"expected {original} at {position}, got {result[position - 1]}")
        result[position - 1] = replacement
    return "".join(result)


def audit_pdb(name, sequence, start, end, offset, expected_mismatches):
    data = (SOURCE / name).read_bytes()
    if digest(data) != EXPECTED_PDB[name]:
        raise ValueError(f"unexpected PDB checksum for {name}")
    residues = {}
    for line in data.decode("ascii").splitlines():
        if not line.startswith("ATOM  ") or line[21:22] != "A":
            continue
        position = int(line[22:26])
        if not start <= position <= end:
            continue
        if line[26:27] != " ":
            raise ValueError(f"unexpected insertion code at {position}")
        residue = AA[line[17:20]]
        if position in residues and residues[position] != residue:
            raise ValueError(f"conflicting residue identities at {position}")
        residues[position] = residue
    mismatches = {p: aa for p, aa in residues.items() if aa != sequence[p + offset - 1]}
    if mismatches != expected_mismatches:
        raise ValueError(f"unexpected {name} mismatches: {mismatches}")
    return {"sha256": digest(data), "chain": "A", "observed": len(residues),
            "missing_positions": [p for p in range(start, end + 1) if p not in residues],
            "mismatches": [{"pdb_position": p, "deposited": aa,
                            "reference_position": p + offset,
                            "reference": sequence[p + offset - 1]} for p, aa in mismatches.items()]}


def main():
    sod, sod_meta = fasta("P08294.fasta", "P08294", 240)
    cx, cx_meta = fasta("P61073.fasta", "P61073", 352)
    panel = {
        "SOD3_reference": sod,
        "SOD3_C195S_mature": mutate(sod, [(213, "C", "S")]),
        "SOD3_R213G_mature": mutate(sod, [(231, "R", "G")]),
        "SOD3_N180A_R186A_mature": mutate(sod, [(198, "N", "A"), (204, "R", "A")]),
        "CXCR4_reference": cx,
        "CXCR4_R334X": cx[:333] if cx[333] == "R" else None,
        "CXCR4_E343K": mutate(cx, [(343, "E", "K")]),
        "CXCR4_E343D": mutate(cx, [(343, "E", "D")]),
    }
    if panel["CXCR4_R334X"] is None:
        raise ValueError("expected arginine at CXCR4 position 334")
    result = {
        "scope": "Sequence designs only; not prepared structures or simulation inputs.",
        "numbering": "SOD3 names use mature numbering; sequences use P08294 precursor numbering. CXCR4 uses P61073 numbering.",
        "fasta_sources": {"P08294": sod_meta, "P61073": cx_meta},
        "deposited_audit": {
            "2JLP": audit_pdb("2jlp.pdb", sod, 38, 205, 18, {40: "T"}),
            "3ODU": audit_pdb("3odu.pdb", cx, 2, 319, 0, {125: "W"}),
        },
        "sequences": {name: {"length": len(seq), "sha256": digest(seq.encode()), "sequence": seq} for name, seq in panel.items()},
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
