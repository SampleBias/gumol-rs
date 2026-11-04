#!/usr/bin/env python3
"""Generate incomplete, unparameterized reference scaffolds for inspection.

The SOD3 construct lacks the tail and other regions; CXCR4 retains an explicit
chain break and lacks both termini. These files are not simulation inputs.
"""

import hashlib
import json
import random
import tempfile
from pathlib import Path

from openmm.app import PDBFile
from pdbfixer import PDBFixer
from prepare_candidate_sequences import AA, fasta

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "source"
OUTPUT = SOURCE / "derived"
EXPECTED = {
    "2jlp.pdb": "d15a1c5109d4264fbbd644e12d9eb169a851b2b732d8ceb20b2ca86c94cdbd40",
    "3odu.pdb": "398ddce7a1f7dbe35df064f1b38e70686ba74e30c663bc718fad4cfae24f78f1",
}


def filtered(name):
    data = (SOURCE / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != EXPECTED[name]:
        raise ValueError(f"unexpected source checksum for {name}")
    lines = []
    new_chain = False
    for line in data.decode("ascii").splitlines():
        if line[21:22] != "A" or line[16:17] not in (" ", "A"):
            continue
        if line.startswith("ATOM  "):
            number = int(line[22:26])
            lower, upper = (38, 205) if name == "2jlp.pdb" else (2, 319)
            if not lower <= number <= upper:
                continue
            # TRP and LEU share some atom names but not their bond geometry.
            # Rebuild the LEU sidechain beyond CB instead of reusing the ring.
            if name == "3odu.pdb" and number == 125 and line[12:16].strip() not in {"N", "CA", "C", "O", "CB"}:
                continue
            if name == "3odu.pdb" and number >= 230:
                if not new_chain:
                    lines.append("TER")
                    new_chain = True
                line = line[:21] + "B" + line[22:]
            lines.append(line[:16] + " " + line[17:])
        elif name == "2jlp.pdb" and line.startswith("HETATM") and line[76:78].strip() in {"CU", "ZN"}:
            lines.append(line[:16] + " " + line[17:])
    return "\n".join(lines + ["TER", "END", ""])


def build(source, mutation, output):
    with tempfile.TemporaryDirectory() as temporary:
        raw = Path(temporary) / "filtered.pdb"
        raw.write_text(filtered(source))
        fixer = PDBFixer(filename=str(raw))
        fixer.applyMutations([mutation], "A")
        fixer.findMissingResidues()
        missing_residues = {str(key): value for key, value in fixer.missingResidues.items()}
        fixer.missingResidues = {}
        fixer.findMissingAtoms()
        missing_atoms = sum(len(atoms) for atoms in fixer.missingAtoms.values())
        fixer.missingTerminals = {}
        random.seed(0)
        fixer.addMissingAtoms()
        with output.open("w") as handle:
            handle.write("REMARK INCOMPLETE REFERENCE SCAFFOLD; NOT A SIMULATION INPUT\n")
            PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)
    return {"source": source, "mutation": mutation, "missing_residues_reported_from_filtered_pdb": missing_residues,
            "missing_heavy_atoms_built": missing_atoms, "output": str(output.relative_to(ROOT)),
            "sha256": hashlib.sha256(output.read_bytes()).hexdigest()}


def verify(output, sequence, ranges, offset):
    found = {}
    atoms = []
    for line in output.read_text().splitlines():
        if line.startswith("HETATM"):
            atoms.append(line[76:78].strip().upper())
        if not line.startswith("ATOM  "):
            continue
        chain, pos = line[21], int(line[22:26])
        residue = AA[line[17:20]]
        key = (chain, pos)
        if key in found and found[key] != residue:
            raise ValueError(f"conflicting residue identity {key}")
        found[key] = residue
    expected = {(chain, pos): sequence[pos + offset - 1] for chain, start, end in ranges for pos in range(start, end + 1)}
    if found != expected:
        raise ValueError(f"scaffold sequence or coverage mismatch: {output}")
    if offset == 18 and sorted(atoms) != ["CU", "ZN"]:
        raise ValueError(f"expected one Cu and one Zn, found {atoms}")
    return {"observed_residues": len(found), "chains": sorted({c for c, _ in found}), "hetero_elements": atoms}


def main():
    OUTPUT.mkdir(exist_ok=True)
    records = [
        build("2jlp.pdb", "THR-40-ALA", OUTPUT / "sod3-reference-scaffold.pdb"),
        build("3odu.pdb", "TRP-125-LEU", OUTPUT / "cxcr4-reference-scaffold.pdb"),
    ]
    sod, _ = fasta("P08294.fasta", "P08294", 240)
    cx, _ = fasta("P61073.fasta", "P61073", 352)
    records[0]["sequence_check"] = verify(OUTPUT / "sod3-reference-scaffold.pdb", sod, [("A", 38, 205)], 18)
    records[1]["sequence_check"] = verify(OUTPUT / "cxcr4-reference-scaffold.pdb", cx, [("A", 27, 229), ("B", 230, 319)], 0)
    print(json.dumps({"scope": "Incomplete scaffolds, not simulation inputs", "records": records}, indent=2))


if __name__ == "__main__":
    main()
