#!/usr/bin/env python3
"""Produce sequence-only SOD3 model targets from the pinned Phase 3 source."""

import json
from pathlib import Path

import audit_sequence_panel as source

HERE = Path(__file__).resolve().parent
ROLES = {
    "SOD3_reference": "reference",
    "SOD3_C195S_mature": "candidate",
    "SOD3_R213G_mature": "candidate",
    "SOD3_N180A_R186A_mature": "unranked_control",
}


def build():
    fasta = source.read_pinned("P08294.fasta").splitlines()
    if not fasta[0].startswith(">sp|P08294|"):
        raise ValueError("unexpected source identity")
    reference = "".join(fasta[1:])
    panel_bytes = (source.STUDY / "candidate-sequences.json").read_bytes()
    panel = json.loads(panel_bytes)["sequences"]
    audited = source.validate_panel(reference, panel)
    targets = {}
    for name, role in ROLES.items():
        mature = panel[name]["sequence"][18:]
        targets[name] = {
            "role": role,
            "chain_ids": list("ABCD"),
            "candidate_mature_sequence": mature,
            "candidate_mature_sequence_sha256": source.sha(mature.encode("ascii")),
            "length_per_chain": len(mature),
            "substitutions": audited[name]["substitutions"],
        }
    return {
        "schema_version": 1,
        "scope": "Sequence-only working targets; not structures, topology, or biological approval",
        "numbering": "mature positions 1-222 map to P08294 precursor positions 19-240",
        "caveats": ["mature cleavage and terminal processing remain open",
                    "chain labels specify targets, not established tetramer placement",
                    "chemical states, glycans, metal parameters and disulfide links remain open"],
        "reference_fasta_sha256": source.PINS["P08294.fasta"],
        "candidate_sequences_json_sha256": source.sha(panel_bytes),
        "generator_sha256": source.sha(Path(__file__).read_bytes()),
        "sequence_audit_script_sha256": source.sha(Path(source.__file__).read_bytes()),
        "targets": targets,
    }


def main():
    print(json.dumps(build(), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
