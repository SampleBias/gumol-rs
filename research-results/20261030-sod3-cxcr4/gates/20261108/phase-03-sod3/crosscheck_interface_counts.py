#!/usr/bin/env python3
"""Cross-check the stored contact report using scalar Python distance enumeration."""

import hashlib
import itertools
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPECTED = "d15a1c5109d4264fbbd644e12d9eb169a851b2b732d8ceb20b2ca86c94cdbd40"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def main():
    source = (HERE / "sources/2jlp.pdb").read_bytes()
    report_data = (HERE / "2jlp-interfaces.json").read_bytes()
    if digest(source) != EXPECTED:
        raise ValueError("source checksum mismatch")
    report = json.loads(report_data)
    if report["source_sha256"] != EXPECTED:
        raise ValueError("report source checksum mismatch")
    parsed = [line for line in source.decode("ascii").splitlines() if line.startswith("ATOM  ")]
    comparisons = {}
    for conformer in "AB":
        atoms = {chain: [] for chain in "ABCD"}
        for line in parsed:
            if line[16] not in (" ", conformer):
                continue
            chain = line[21]
            if chain not in atoms or line[26] != " " or line[76:78].strip() not in ("C", "N", "O", "S"):
                raise ValueError("unexpected source record")
            atoms[chain].append((int(line[22:26]), tuple(float(line[i:i + 8]) for i in (30, 38, 46))))
        comparisons[conformer] = {}
        for a, b in itertools.combinations("ABCD", 2):
            minimum = math.inf
            counts = {4.0: 0, 5.0: 0}
            residues = {4.0: set(), 5.0: set()}
            for ai, ax in atoms[a]:
                for bi, bx in atoms[b]:
                    distance = math.dist(ax, bx)
                    minimum = min(minimum, distance)
                    for cutoff in counts:
                        if distance <= cutoff:
                            counts[cutoff] += 1
                            residues[cutoff].add((ai, bi))
            expected = report["variants"][conformer]["chain_pairs"][a + b]
            if abs(expected["minimum_distance_angstrom"] - minimum) > 0.00000051:
                raise ValueError(f"minimum mismatch: {conformer} {a+b}")
            for cutoff in counts:
                check = expected["cutoffs"][str(cutoff)]
                if (check["atom_pairs"] != counts[cutoff] or
                        check["residue_position_pairs"] != [list(pair) for pair in sorted(residues[cutoff])]):
                    raise ValueError(f"contact mismatch: {conformer} {a+b} {cutoff}")
            comparisons[conformer][a + b] = "pass"
    print(json.dumps({"status": "pass", "scope": "Scalar cross-check of the same deposited coordinates and cutoff definitions; not independent biological validation",
                      "source_sha256": digest(source), "interface_report_sha256": digest(report_data),
                      "script_sha256": digest(Path(__file__).read_bytes()), "pairs": comparisons}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
