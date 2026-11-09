#!/usr/bin/env python3
"""Create an incomplete, protein-only 2JLP inspection scaffold with A40."""

import sys

import audit_sequence_panel as source

EXPECTED_THR = {"N", "CA", "C", "O", "CB", "OG1", "CG2"}
DROP = {"OG1", "CG2"}


def build(pdb):
    observed = {chain: set() for chain in "ABCD"}
    terminators = {}
    for line in pdb.splitlines():
        if line.startswith("TER   "):
            if len(line) < 27 or line[21] not in observed or line[21] in terminators:
                raise ValueError("unexpected TER record")
            terminators[line[21]] = line
    if set(terminators) != set(observed):
        raise ValueError("missing chain terminator")
    records = []
    previous_chain = None
    for line in pdb.splitlines():
        if not line.startswith("ATOM  "):
            continue
        if len(line) < 78 or line[21] not in observed or line[26] != " ":
            raise ValueError("unexpected source record")
        chain, alt, position = line[21], line[16], int(line[22:26])
        if alt not in (" ", "A", "B"):
            raise ValueError("unexpected alternate")
        if alt == "B":
            continue
        if chain != previous_chain:
            if chain in (r[21] for r in records if r.startswith("ATOM  ")):
                raise ValueError("non-contiguous chain")
            if previous_chain is not None:
                records.append(terminators[previous_chain])
            previous_chain = chain
        if position == 40:
            name = line[12:16].strip()
            if line[17:20] != "THR" or alt != " " or name not in EXPECTED_THR or name in observed[chain]:
                raise ValueError(f"unexpected residue 40 in chain {chain}")
            observed[chain].add(name)
            if name in DROP:
                continue
            line = line[:17] + "ALA" + line[20:]
        records.append(line[:16] + " " + line[17:])
    if any(atoms != EXPECTED_THR for atoms in observed.values()):
        raise ValueError("incomplete residue 40 source")
    header = [
        "REMARK 950 INCOMPLETE PROTEIN-ONLY INSPECTION SCAFFOLD; NOT A SIMULATION MODEL",
        "REMARK 950 SOURCE 2JLP SHA256 " + source.PINS["2jlp.pdb"],
        "REMARK 950 RETAINS BLANK AND A ALTERNATES; ALTERNATE LABELS REMOVED",
        "REMARK 950 RESIDUE 40 THR TO ALA; OG1 AND CG2 REMOVED IN EACH CHAIN",
        "REMARK 950 ALL HETATM REMOVED INCLUDING CU, ZN AND WATER; NO HYDROGENS OR TOPOLOGY",
        "REMARK 950 MISSING TERMINI AND ASSEMBLY, DISULFIDES AND CHEMISTRY ARE UNRESOLVED",
    ]
    return "\n".join(header + records + [terminators[previous_chain], "END"]) + "\n"


def main():
    sys.stdout.write(build(source.read_pinned("2jlp.pdb")))


if __name__ == "__main__":
    main()
