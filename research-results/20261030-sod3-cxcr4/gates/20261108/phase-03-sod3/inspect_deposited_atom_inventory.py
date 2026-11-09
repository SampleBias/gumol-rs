#!/usr/bin/env python3
"""Run the model-name checker on each deposited protein alternate separately."""

import json
from pathlib import Path

import audit_prepared_model as model
import audit_sequence_panel as source
import build_model_targets


def select_alternate(pdb, alt):
    if alt not in ("A", "B"):
        raise ValueError("unsupported alternate")
    selected = []
    for line in pdb.splitlines():
        if line.startswith("ATOM  "):
            if line[16] not in (" ", alt):
                continue
            line = line[:16] + " " + line[17:]
        selected.append(line)
    return "\n".join(selected) + "\n"


def main():
    pdb = source.read_pinned("2jlp.pdb")
    target = build_model_targets.build()["targets"]["SOD3_reference"]
    result = {
        "scope": "In-memory alternate filtering for source atom inventory only; no prepared coordinates or scientific validation",
        "source_pdb_sha256": source.PINS["2jlp.pdb"],
        "script_sha256": source.sha(Path(__file__).read_bytes()),
        "model_auditor_sha256": source.sha(Path(model.__file__).read_bytes()),
        "model_target_generator_sha256": source.sha(Path(build_model_targets.__file__).read_bytes()),
        "alternate_policy": "retain blank and selected A or B protein ATOM records, clear alternate labels in memory; HETATM records ignored by checker",
        "alternates": {alt: model.audit_text(select_alternate(pdb, alt), target) for alt in "AB"},
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
