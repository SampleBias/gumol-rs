#!/usr/bin/env python3
"""Describe raw 2JLP interchain contacts; no symmetry mates or biological inference."""

import hashlib
import itertools
import json
import math
import platform
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "sources" / "2jlp.pdb"
SOURCE_HASH = "d15a1c5109d4264fbbd644e12d9eb169a851b2b732d8ceb20b2ca86c94cdbd40"
CUTOFFS = (4.0, 5.0)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def parse_atoms(pdb, conformer):
    if conformer not in ("A", "B"):
        raise ValueError("conformer must be A or B")
    chains = {c: [] for c in "ABCD"}
    seen = set()
    for line in pdb.splitlines():
        if not line.startswith("ATOM  "):
            continue
        if len(line) < 78:
            raise ValueError("truncated ATOM record")
        chain, alt, insertion = line[21], line[16], line[26]
        if chain not in chains or insertion != " " or alt not in (" ", "A", "B"):
            raise ValueError("unexpected chain, insertion code or alternate")
        if alt not in (" ", conformer):
            continue
        element = line[76:78].strip().upper()
        if element not in ("C", "N", "O", "S"):
            raise ValueError(f"unexpected element: {element}")
        number, atom, residue = int(line[22:26]), line[12:16].strip(), line[17:20].strip()
        key = (chain, number, atom)
        if key in seen:
            raise ValueError(f"duplicate atom in selected conformer: {key}")
        seen.add(key)
        xyz = tuple(float(line[i:i + 8]) for i in (30, 38, 46))
        occupancy = float(line[54:60])
        if not all(math.isfinite(x) for x in (*xyz, occupancy)) or not 0 < occupancy <= 1:
            raise ValueError("invalid coordinate or occupancy")
        chains[chain].append({"atom": atom, "residue": residue, "position": number,
                              "alt": alt.strip(), "xyz": xyz})
    if any(not chain for chain in chains.values()):
        raise ValueError("missing chain")
    return chains


def contacts(left, right, cutoffs=CUTOFFS):
    if not left or not right or not cutoffs or any(not math.isfinite(c) or c <= 0 for c in cutoffs):
        raise ValueError("nonempty atoms and positive finite cutoffs required")
    x = np.asarray([a["xyz"] for a in left], dtype=np.float64)
    y = np.asarray([a["xyz"] for a in right], dtype=np.float64)
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("nonfinite coordinates")
    d2 = ((x[:, None, :] - y[None, :, :]) ** 2).sum(axis=2)
    nearest = np.unravel_index(np.argmin(d2), d2.shape)
    first, second = left[nearest[0]], right[nearest[1]]
    def atom_label(atom):
        return {k: atom[k] for k in ("position", "residue", "atom", "alt")}
    summary = {"minimum_distance_angstrom": round(math.sqrt(float(d2[nearest])), 6),
               "closest_atoms": [atom_label(first), atom_label(second)], "cutoffs": {}}
    for cutoff in cutoffs:
        i, j = np.nonzero(d2 <= cutoff * cutoff)
        pairs = sorted({(left[a]["position"], right[b]["position"]) for a, b in zip(i, j)})
        summary["cutoffs"][str(cutoff)] = {
            "atom_pairs": len(i), "residue_pairs": len(pairs),
            "left_residues": sorted({a for a, _ in pairs}),
            "right_residues": sorted({b for _, b in pairs}),
            "residue_position_pairs": pairs,
        }
    return summary


def main():
    data = SOURCE.read_bytes()
    if sha(data) != SOURCE_HASH:
        raise ValueError("2JLP checksum mismatch")
    variants = {}
    for alt in ("A", "B"):
        chains = parse_atoms(data.decode("ascii"), alt)
        variants[alt] = {
            "protein_heavy_atom_counts": {c: len(atoms) for c, atoms in chains.items()},
            "chain_pairs": {a + b: contacts(chains[a], chains[b])
                            for a, b in itertools.combinations("ABCD", 2)},
        }
    report = {
        "scope": "Static deposited ATOM coordinates only; distances are not biological-assembly validation",
        "source_sha256": sha(data), "script_sha256": sha(Path(__file__).read_bytes()),
        "python_version": platform.python_version(), "numpy_version": np.__version__,
        "coordinates": "Untransformed 2JLP asymmetric unit, protein heavy atoms only; no symmetry mates, HETATM, missing atoms or hydrogens",
        "conformer_policy": "blank plus A, and blank plus B, evaluated separately; no averaging or occupancy weighting",
        "contact_definition": "all heavy-atom pairs at distance <= cutoff, in angstroms; cutoff is descriptive, not a biological criterion",
        "variants": variants,
    }
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
