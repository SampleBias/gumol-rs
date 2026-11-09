#!/usr/bin/env python3
"""Check candidate SOD3 PDB sequences and standard heavy-atom names only."""

import argparse
import json
import math
from pathlib import Path

import audit_sequence_panel as source
import build_model_targets

HERE = Path(__file__).resolve().parent
ONE_TO_THREE = {v: k for k, v in source.AA.items()}
BACKBONE = {"N", "CA", "C", "O"}
SIDECHAINS = {
    "ALA": "CB", "ARG": "CB CG CD NE CZ NH1 NH2", "ASN": "CB CG OD1 ND2",
    "ASP": "CB CG OD1 OD2", "CYS": "CB SG", "GLN": "CB CG CD OE1 NE2",
    "GLU": "CB CG CD OE1 OE2", "GLY": "", "HIS": "CB CG ND1 CD2 CE1 NE2",
    "ILE": "CB CG1 CG2 CD1", "LEU": "CB CG CD1 CD2", "LYS": "CB CG CD CE NZ",
    "MET": "CB CG SD CE", "PHE": "CB CG CD1 CD2 CE1 CE2 CZ", "PRO": "CB CG CD",
    "SER": "CB OG", "THR": "CB OG1 CG2", "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH", "VAL": "CB CG1 CG2",
}


def audit_text(pdb, target):
    sequence = target["candidate_mature_sequence"]
    if len(sequence) != 222 or target["chain_ids"] != list("ABCD"):
        raise ValueError("invalid target")
    residues = {c: {} for c in "ABCD"}
    errors, hetero_count, model_count = [], 0, 0
    for number, line in enumerate(pdb.splitlines(), start=1):
        if line.startswith("MODEL "):
            model_count += 1
            if model_count > 1:
                errors.append({"line": number, "error": "multiple MODEL records"})
        if line.startswith("HETATM"):
            hetero_count += 1
            continue
        if not line.startswith("ATOM  "):
            continue
        if len(line) < 78:
            errors.append({"line": number, "error": "short ATOM record"})
            continue
        chain, alt, insertion = line[21], line[16], line[26]
        atom, residue, element = line[12:16].strip(), line[17:20].strip(), line[76:78].strip().upper()
        if chain not in residues or alt != " " or insertion != " ":
            errors.append({"line": number, "error": "unexpected chain, alternate location, or insertion code"})
            continue
        try:
            position = int(line[22:26])
            xyz = [float(line[i:i + 8]) for i in (30, 38, 46)]
            occupancy = float(line[54:60])
        except ValueError:
            errors.append({"line": number, "error": "invalid position, coordinates, or occupancy"})
            continue
        if not all(math.isfinite(x) for x in (*xyz, occupancy)) or not 0 < occupancy <= 1:
            errors.append({"line": number, "error": "nonfinite coordinates or invalid occupancy"})
            continue
        if not 1 <= position <= 222 or residue not in SIDECHAINS:
            errors.append({"line": number, "error": "unexpected position or residue name"})
            continue
        if element in ("H", "D"):
            continue
        if element not in ("C", "N", "O", "S") or not atom or atom[0] != element:
            errors.append({"line": number, "error": "missing or inconsistent heavy-atom element"})
            continue
        entry = residues[chain].setdefault(position, {"residue": residue, "atoms": set()})
        if entry["residue"] != residue:
            errors.append({"line": number, "error": "conflicting residue identities"})
            continue
        if atom in entry["atoms"]:
            errors.append({"line": number, "error": "duplicate atom"})
            continue
        entry["atoms"].add(atom)
    chain_reports = {}
    for chain in "ABCD":
        missing = sorted(set(range(1, 223)) - set(residues[chain]))
        mismatches, incomplete = [], []
        for pos, entry in sorted(residues[chain].items()):
            expected = ONE_TO_THREE[sequence[pos - 1]]
            if entry["residue"] != expected:
                mismatches.append({"position": pos, "expected": expected, "actual": entry["residue"]})
            # Audit the actual residue's atom set independently of its sequence identity.
            atoms = BACKBONE | set(SIDECHAINS[entry["residue"]].split())
            allowed = atoms | ({"OXT"} if pos == 222 else set())
            missing_atoms, extra_atoms = sorted(atoms - entry["atoms"]), sorted(entry["atoms"] - allowed)
            if missing_atoms or extra_atoms:
                incomplete.append({"position": pos, "residue": entry["residue"],
                                   "missing": missing_atoms, "unexpected": extra_atoms})
        chain_reports[chain] = {"observed_residue_count": len(residues[chain]),
                                "missing_positions": missing, "sequence_mismatches": mismatches,
                                "atom_inventory_issues": incomplete}
    passed = not errors and all(not (r["missing_positions"] or r["sequence_mismatches"] or r["atom_inventory_issues"])
                                for r in chain_reports.values())
    return {"status": "pass" if passed else "fail", "errors": errors,
            "ignored_hetatm_count": hetero_count, "chains": chain_reports,
            "scope": "Only protein residue identities, coordinates present, and standard heavy-atom names; not geometry, topology, chemistry, alternate processing, or scientific validation"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("construct", choices=list(build_model_targets.ROLES))
    parser.add_argument("pdb", type=Path)
    args = parser.parse_args()
    targets = build_model_targets.build()
    data = args.pdb.read_bytes()
    result = audit_text(data.decode("ascii"), targets["targets"][args.construct])
    result.update({"construct": args.construct, "input_sha256": source.sha(data),
                   "audit_script_sha256": source.sha(Path(__file__).read_bytes()),
                   "target_generator_sha256": targets["generator_sha256"],
                   "candidate_sequences_json_sha256": targets["candidate_sequences_json_sha256"],
                   "candidate_mature_sequence_sha256": targets["targets"][args.construct]["candidate_mature_sequence_sha256"]})
    print(json.dumps(result, indent=2, sort_keys=True))
    raise SystemExit(0 if result["status"] == "pass" else 1)


if __name__ == "__main__":
    main()
