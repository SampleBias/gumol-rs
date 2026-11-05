#!/usr/bin/env python3
"""Extract and audit 8K3Z CXCR4 chain A as an active-state starting scaffold.

This is a truncated ligand/G-protein-free coordinate extraction, not a
simulation-ready apo receptor or a full-length candidate model. It makes no
mutation, cap, protonation, glycosylation or force-field assignment.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import openmm
from openmm.app import PDBFile
from openmm.app.internal.pdbx.reader.PdbxReader import PdbxReader
from openmm.unit import angstrom
from pdbfixer import PDBFixer


CIF_SHA256 = "1a46db86edcdb1a84b8194198652e769667aaafb78f16de0af4bc7143ffa7169"
FASTA_SHA256 = "bf8272d554fb8faa1159ffa93db85dcdb64063cfdc8b8ebf8965a9cd4df6372d"
THREE = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
                 "ARNDCQEGHILKMFPSTWYV"))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(cif, fasta, output_dir):
    if digest(cif) != CIF_SHA256 or digest(fasta) != FASTA_SHA256:
        raise ValueError("input checksum differs from the audited 8K3Z or P61073 source")
    if output_dir.exists():
        raise FileExistsError(output_dir)
    sequence = "".join(line.strip() for line in fasta.read_text().splitlines() if not line.startswith(">"))
    if len(sequence) != 352:
        raise ValueError("unexpected reference sequence length")
    with cif.open() as handle:
        blocks = []
        PdbxReader(handle).read(blocks)
    table = blocks[0].getObj("atom_site")
    cols = {name: table.getAttributeIndex(name) for name in
            ("group_PDB", "auth_asym_id", "label_alt_id", "pdbx_PDB_model_num")}
    chain_rows = [row for row in table.getRowList() if row[cols["group_PDB"]] == "ATOM"
                  and row[cols["auth_asym_id"]] == "A"]
    if not chain_rows or any(row[cols["label_alt_id"]] not in (".", "?")
                             or row[cols["pdbx_PDB_model_num"]] != "1" for row in chain_rows):
        raise ValueError("alternate coordinates or multiple models require explicit selection")

    fixer = PDBFixer(filename=str(cif))
    fixer.removeChains([i for i, chain in enumerate(fixer.topology.chains()) if chain.id != "A"])
    fixer.removeHeterogens(keepWater=False)
    residues = list(fixer.topology.residues())
    if [r.id for r in residues] != [str(i) for i in range(25, 321)]:
        raise ValueError("receptor coordinates are not exactly residues 25–320")
    if any(r.name not in THREE or THREE[r.name] != sequence[int(r.id)-1] for r in residues):
        raise ValueError("receptor residues do not match the canonical sequence")
    if fixer.topology.getNumAtoms() != len(chain_rows):
        raise ValueError("source and extracted receptor atom counts differ")
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    if fixer.missingResidues or fixer.missingAtoms:
        raise ValueError("internal residue or heavy atom is missing")
    terminals = {r.id: list(names) for r, names in fixer.missingTerminals.items()}
    if terminals != {"320": ["OXT"]}:
        raise ValueError(f"unexpected terminal atoms: {terminals}")
    positions = fixer.positions.value_in_unit(angstrom)
    peptide = []
    for first, second in zip(residues, residues[1:]):
        left = [a for a in first.atoms() if a.name == "C"]
        right = [a for a in second.atoms() if a.name == "N"]
        if len(left) != 1 or len(right) != 1:
            raise ValueError("missing or ambiguous peptide atom")
        distance = math.dist(positions[left[0].index], positions[right[0].index])
        if not 1.15 < distance < 1.8:
            raise ValueError(f"unusual peptide distance {first.id}/{second.id}: {distance} A")
        peptide.append((int(first.id), int(second.id), distance))
    sg = [(r.id, a) for r in residues if r.name == "CYS" for a in r.atoms() if a.name == "SG"]
    close_sulfur = [{"residues": [int(ri), int(rj)],
                     "distance_A": math.dist(positions[ai.index], positions[aj.index])}
                    for k, (ri, ai) in enumerate(sg) for rj, aj in sg[k+1:]
                    if math.dist(positions[ai.index], positions[aj.index]) < 2.5]
    output_dir.mkdir(parents=True, exist_ok=False)
    output = output_dir / "cxcr4-8k3z-active-scaffold.pdb"
    with output.open("x") as handle:
        handle.write("REMARK ACTIVE-STATE EXTRACT; TRUNCATED; NO LIGAND; NOT A SIMULATION INPUT\n")
        PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)
    reloaded = PDBFile(str(output))
    original_atoms = list(fixer.topology.atoms())
    output_atoms = list(reloaded.topology.atoms())
    if (len(output_atoms) != len(original_atoms)
            or any((a.residue.chain.id, a.residue.id, a.name, a.element.symbol)
                   != (b.residue.chain.id, b.residue.id, b.name, b.element.symbol)
                   for a, b in zip(original_atoms, output_atoms))):
        raise ValueError("output atom identity or order differs from source")
    serialized_positions = reloaded.positions.value_in_unit(angstrom)
    maximum_deviation = max(math.dist(a, b) for a, b in zip(positions, serialized_positions))
    if maximum_deviation > 0.001:
        raise ValueError("serialized coordinates differ beyond PDB rounding")
    record = {"scope": "Active-state truncated CXCR4 heavy-atom scaffold; not a simulation input",
              "source": "https://www.rcsb.org/structure/8K3Z", "source_sha256": CIF_SHA256,
              "fasta_sha256": FASTA_SHA256, "openmm_version": openmm.version.version,
              "chain": "A", "canonical_range": [25, 320], "reference_length": len(sequence),
              "observed_residues": len(residues), "observed_atoms": fixer.topology.getNumAtoms(),
              "max_output_coordinate_deviation_A": maximum_deviation,
              "sequence_mismatches": [], "source_alternates": "none for chain A protein atoms",
              "missing_internal_heavy_atoms_reported_by_pdbfixer": 0,
              "missing_terminal_atoms_reported_by_pdbfixer": terminals,
              "max_peptide_C_N_A": max(x[2] for x in peptide),
              "peptide_229_230_C_N_A": next(d for a, b, d in peptide if a == 229 and b == 230),
              "close_cysteine_sulfur_pairs_A": close_sulfur,
              "missing_canonical_residues": list(range(1, 25)) + list(range(321, 353)),
              "limitations": ["CXCL12/G protein-bound active conformation; partners omitted from extraction",
                              "missing canonical N and C termini including all planned tail variants",
                              "no terminal chemistry, hydrogens, glycans, membrane or force field",
                              "not evidence that extracted isolated receptor retains active state"],
              "output": output.name, "output_sha256": digest(output)}
    (output_dir / "manifest.json").write_text(json.dumps(record, indent=2) + "\n")
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", type=Path)
    parser.add_argument("fasta", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    print(json.dumps(build(args.cif, args.fasta, args.output_dir), indent=2))


if __name__ == "__main__":
    main()
