#!/usr/bin/env python3
"""Audit the pinned 2JLP source and sequence-only SOD3 panel; no models are built."""

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[2]
PINS = {
    "2jlp.pdb": "d15a1c5109d4264fbbd644e12d9eb169a851b2b732d8ceb20b2ca86c94cdbd40",
    "P08294.fasta": "17ba3c1db7e6521d9bbb03fc8e3b58e2af5e519a0821708133461d2108256610",
}
AA = dict(zip("ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(), "ACDEFGHIKLMNPQRSTVWY"))
PANEL = {
    "SOD3_reference": {},
    "SOD3_C195S_mature": {195: ("C", "S")},
    "SOD3_R213G_mature": {213: ("R", "G")},
    "SOD3_N180A_R186A_mature": {180: ("N", "A"), 186: ("R", "A")},
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_pinned(name):
    data = (HERE / "sources" / name).read_bytes()
    if sha(data) != PINS[name]:
        raise ValueError(f"checksum mismatch: {name}")
    return data.decode("ascii")


def validate_panel(reference, panel):
    if len(reference) != 240 or any(aa not in AA.values() for aa in reference):
        raise ValueError("reference must contain 240 standard amino acids")
    results = {}
    for name, mutations in PANEL.items():
        record = panel[name]
        sequence = record["sequence"]
        if len(sequence) != len(reference) or record["length"] != len(sequence):
            raise ValueError(f"invalid length: {name}")
        if sha(sequence.encode("ascii")) != record["sha256"]:
            raise ValueError(f"sequence checksum mismatch: {name}")
        changes = []
        for i, (expected, actual) in enumerate(zip(reference, sequence), start=1):
            if expected != actual:
                changes.append((i, expected, actual))
        wanted = sorted((position + 18, old, new) for position, (old, new) in mutations.items())
        if changes != wanted:
            raise ValueError(f"unexpected substitutions: {name}: {changes!r}")
        results[name] = {
            "precursor_length": len(sequence),
            "precursor_sequence_sha256": record["sha256"],
            "mature_sequence_sha256": sha(sequence[18:].encode("ascii")),
            "substitutions": [{"mature": pos - 18, "precursor": pos, "from": old, "to": new}
                              for pos, old, new in changes],
        }
    return results


def inspect_coordinates(pdb, reference):
    chains = {c: {} for c in "ABCD"}
    for line in pdb.splitlines():
        if not line.startswith("ATOM  "):
            continue
        chain, ins, name = line[21], line[26], line[17:20]
        if chain not in chains or ins != " " or name not in AA:
            raise ValueError(f"unexpected ATOM identity: {line!r}")
        position = int(line[22:26])
        if not 1 <= position <= 222:
            raise ValueError(f"position out of range: {chain}:{position}")
        old = chains[chain].setdefault(position, AA[name])
        if old != AA[name]:
            raise ValueError(f"conflicting residues: {chain}:{position}")
    result = {}
    for chain, coords in chains.items():
        if not coords:
            raise ValueError(f"empty chain: {chain}")
        differences = [{"mature": pos, "precursor": pos + 18, "deposited": aa,
                        "canonical": reference[pos + 17]}
                       for pos, aa in sorted(coords.items()) if aa != reference[pos + 17]]
        if differences != [{"mature": 40, "precursor": 58, "deposited": "T", "canonical": "A"}]:
            raise ValueError(f"unexpected source/reference differences: {chain}: {differences!r}")
        result[chain] = {
            "observed_count": len(coords),
            "observed_positions": sorted(coords),
            "missing_positions": [i for i in range(1, 223) if i not in coords],
            "source_canonical_differences": differences,
            "panel_sites": {str(i): coords.get(i) for i in (180, 186, 195, 213)},
        }
    return result


def main():
    fasta = read_pinned("P08294.fasta").splitlines()
    if len(fasta) < 2 or not fasta[0].startswith(">sp|P08294|"):
        raise ValueError("unexpected FASTA header")
    reference = "".join(fasta[1:])
    pdb = read_pinned("2jlp.pdb")
    candidate_path = STUDY / "candidate-sequences.json"
    candidate_data = candidate_path.read_bytes()
    panel = json.loads(candidate_data)["sequences"]
    output = {
        "scope": "Sequence-only source and panel audit; no modeled structures or scientific validation",
        "source_sha256": PINS,
        "candidate_sequences_json_sha256": sha(candidate_data),
        "audit_script_sha256": sha(Path(__file__).read_bytes()),
        "numbering": "2JLP position plus 18 gives P08294 precursor position; candidate mature sequence is precursor positions 19-240",
        "mature_sequence_length": len(reference[18:]),
        "panel": validate_panel(reference, panel),
        "chains": inspect_coordinates(pdb, reference),
    }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
