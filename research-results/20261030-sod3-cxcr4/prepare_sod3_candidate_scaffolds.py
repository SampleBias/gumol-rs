#!/usr/bin/env python3
"""Build incomplete SOD3 candidate scaffolds for structural inspection only.

These truncated monomers retain deposited Cu/Zn coordinates but lack the
tail, assembly, explicit solvent, hydrogens and validated metal parameters.
They are not simulation inputs.
"""

import hashlib
import json
import random
import tempfile
from pathlib import Path

from openmm.app import PDBFile
from pdbfixer import PDBFixer

from prepare_candidate_sequences import fasta, mutate
from prepare_reference_scaffolds import OUTPUT, filtered, verify


def build(name, substitutions, reference_changes, reference_sequence):
    output = OUTPUT / f"{name}.pdb"
    if output.exists():
        raise FileExistsError(f"refusing to overwrite {output}")
    with tempfile.TemporaryDirectory() as temporary:
        raw = Path(temporary) / "source.pdb"
        raw.write_text(filtered("2jlp.pdb"))
        fixer = PDBFixer(filename=str(raw))
        fixer.applyMutations(["THR-40-ALA", *substitutions], "A")
        fixer.findMissingResidues()
        fixer.missingResidues = {}
        fixer.findMissingAtoms()
        missing_atoms = sum(len(atoms) for atoms in fixer.missingAtoms.values())
        fixer.missingTerminals = {}
        random.seed(0)
        fixer.addMissingAtoms()
        with output.open("w") as handle:
            handle.write("REMARK INCOMPLETE CANDIDATE SCAFFOLD; NOT A SIMULATION INPUT\n")
            PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)
    sequence = mutate(reference_sequence, reference_changes)
    return {"output": str(output), "sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
            "mature_numbering_substitutions": substitutions,
            "common_reference_reversion_mature": "THR-40-ALA",
            "missing_heavy_atoms_built": missing_atoms,
            "sequence_check": verify(output, sequence, [("A", 38, 205)], 18)}


def main():
    OUTPUT.mkdir(exist_ok=True)
    sequence, _ = fasta("P08294.fasta", "P08294", 240)
    results = [
        build("sod3-C195S-scaffold", ["CYS-195-SER"], [(213, "C", "S")], sequence),
        build("sod3-N180A-R186A-control-scaffold", ["ASN-180-ALA", "ARG-186-ALA"],
              [(198, "N", "A"), (204, "R", "A")], sequence),
    ]
    print(json.dumps({"scope": "Incomplete truncated scaffolds; no parameterization or simulation",
                      "records": results}, indent=2))


if __name__ == "__main__":
    main()
