#!/usr/bin/env python3
"""Independently check that the inspection scaffold changed only documented atoms."""

import json
from pathlib import Path

import audit_sequence_panel as source
import build_reference_core

HERE = Path(__file__).resolve().parent


def verify(pdb, core):
    original = {}
    for line in pdb.splitlines():
        if not line.startswith("ATOM  ") or line[16] == "B":
            continue
        if line[16] not in (" ", "A"):
            raise ValueError("unsupported source alternate")
        key = (line[21], int(line[22:26]), line[12:16].strip())
        if key in original:
            raise ValueError("duplicate selected source atom")
        original[key] = line
    output = {}
    for line in core.splitlines():
        if line.startswith("HETATM"):
            raise ValueError("hetero atom unexpectedly retained")
        if not line.startswith("ATOM  "):
            continue
        key = (line[21], int(line[22:26]), line[12:16].strip())
        if key in output or line[16] != " ":
            raise ValueError("duplicate or alternate output atom")
        output[key] = line
    removed = {(chain, 40, atom) for chain in "ABCD" for atom in ("OG1", "CG2")}
    if set(original) - set(output) != removed or set(output) - set(original):
        raise ValueError("unexpected atom additions or removals")
    for key, actual in output.items():
        before = original[key]
        # Blank the alternate indicator and change the residue name only at 40.
        expected = before[:16] + " " + ("ALA" if key[1] == 40 else before[17:20]) + before[20:]
        if actual != expected:
            raise ValueError(f"unexpected atom record change: {key}")
    if {(c, n) for c, n, _ in output if n == 40} != {(c, 40) for c in "ABCD"}:
        raise ValueError("missing corrected chain")
    return {"status": "pass", "retained_protein_atom_records": len(output),
            "removed_thr40_sidechain_atom_records": len(removed),
            "scope": "Record-level comparison only; not a physical or chemical validation"}


def main():
    pdb = source.read_pinned("2jlp.pdb")
    core_data = (HERE / "reference-core-inspection.pdb").read_bytes()
    report = verify(pdb, core_data.decode("ascii"))
    report.update({"source_pdb_sha256": source.PINS["2jlp.pdb"],
                   "core_sha256": source.sha(core_data),
                   "build_script_sha256": source.sha(Path(build_reference_core.__file__).read_bytes()),
                   "verification_script_sha256": source.sha(Path(__file__).read_bytes())})
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
