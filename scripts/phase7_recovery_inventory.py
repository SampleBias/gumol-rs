#!/usr/bin/env python3
"""Measure the logical contents of the two archived E343D CPU backups and the retained failure."""
import argparse
import json
from pathlib import Path
import sys

from study_attempt import STATIC, digest, failure, load_json, require
from study_backup import verify_backup


GATES = Path(__file__).resolve().parents[1] / "research-results/20261030-sod3-cxcr4/gates"
CLOSEOUT = GATES / "20261124/phase-05-recovery/local-closeout.json"
CLOSEOUT_PIN = "7555015c2bef0292978fd295d3a7723d3ca8f0568709fc75028e29d9a446209a"


def pinned_record(path, pin):
    data = path.read_bytes()
    require(digest(data) == pin, f"{path.name} digest differs")
    return load_json(data), len(data)


def inventory(root):
    closeout, _ = pinned_record(CLOSEOUT, CLOSEOUT_PIN)
    cases = {}
    for condition, transfer in sorted(closeout["transfers"].items()):
        case = root / condition
        terminal = transfer["terminal_record_sha256"]
        receipt = verify_backup(case, terminal)
        require(receipt["run_complete"] and receipt["end"] == 4 and receipt["segments"] == 2,
                "expected a complete four-step engineering chain")
        _, manifest_bytes = pinned_record(case / "chain.json", transfer["manifest_sha256"])
        segments = []
        for i, pin in enumerate((transfer["parent_sha256"], terminal), 1):
            path = case / f"segment-{i}"
            record, record_bytes = pinned_record(path / "attempt.json", pin)
            sizes = {k: v["size"] for k, v in record["files"].items()}
            sizes["attempt.json"] = record_bytes
            segments.append({
                "record_sha256": pin, "start": record["start"], "end": record["end"],
                "file_bytes": sizes, "input_snapshot_bytes": sum(sizes[k] for k in STATIC),
                "total_bytes": sum(sizes.values()), "worker_resource_use": record["resource_use"],
            })
        cases[condition] = {
            "chain_manifest_bytes": manifest_bytes, "segments": segments,
            "backup_bytes": manifest_bytes + sum(s["total_bytes"] for s in segments),
        }

    path = root / "wrong-parent"
    pin = closeout["failed_attempt"]["record_sha256"]
    failed = failure(path, pin)
    record, record_bytes = pinned_record(path / "attempt.json", pin)
    sizes = {k: v["size"] for k, v in record["partial_files"].items()}
    sizes["attempt.json"] = record_bytes
    require(set(sizes) == {p.name for p in path.iterdir()}, "unexpected failed-attempt contents")
    return {
        "schema_version": 1, "kind": "phase7-e343d-recovery-inventory", "phase5_closeout_sha256": CLOSEOUT_PIN,
        "cases": cases, "failed_attempt": {"record_sha256": pin, "stage": failed["stage"],
                                          "file_bytes": sizes, "total_bytes": sum(sizes.values())},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase5", type=Path, help="phase5 directory from the received recovery archive")
    try:
        print(json.dumps(inventory(parser.parse_args().phase5), allow_nan=False, indent=2, sort_keys=True))
    except (OSError, ValueError, KeyError, TypeError) as error:
        sys.exit(str(error))
