#!/usr/bin/env python3
"""Measure the CXCR4 transmembrane backbone in a verified Phase 5 engineering backup."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from phase6_sites import PROTOCOL as SECONDARY_PROTOCOL, resolve

from phase5_membrane_preflight import preflight
from study_attempt import TIMESTEP_FS, chain, read, require, sha
from study_backup import backup_segments, verify_backup

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / "docs/study-readiness/phase-06-primary-protocol-v1.md"


def analyze(backup, terminal_pin, model_start, worker, reader, secondary=False):
    receipt = verify_backup(backup, terminal_pin)
    require(receipt["run_complete"], "a complete Phase 5 chain is required")
    segments = backup_segments(backup, terminal_pin)
    first = segments[0]
    spec = read(first / "spec.json")
    require(spec["ensemble"] == "nvt" and spec["protein"].startswith("CXCR4_"),
            "the primary coordinate path requires fixed-cell CXCR4")
    model = preflight(first / "spec.json", model_start)
    worker, reader = worker.resolve(strict=True), reader.resolve(strict=True)
    reader_pin = sha(reader)
    native_receipt = chain(segments, terminal_pin, worker)
    args = [reader, str(spec["frame_every"]), str(TIMESTEP_FS[spec["profile"]])]
    with tempfile.TemporaryDirectory() as work:
        if secondary:
            mapping = resolve(spec["protein"], model_start)
            require(mapping["topology_sha256"] == model["inputs_sha256"]["topology"] and
                    mapping["selection_sha256"] == model["inputs_sha256"]["selections"], "secondary model differs")
            path = Path(work) / "sites.json"
            path.write_text(json.dumps(mapping["sites"]))
            args.extend(["--secondary", path])
        output = subprocess.run([*args, *segments], capture_output=True)
    require(output.returncode == 0, output.stderr.decode(errors="replace").strip() or "coordinate reader failed")
    measurements = json.loads(output.stdout)
    require(measurements["selected_atoms"] == 592 and
            len(measurements["frames"]) == spec["total_steps"] // spec["frame_every"], "unexpected selection or frame count")
    require(sha(reader) == reader_pin and verify_backup(backup, terminal_pin) == receipt,
            "reader or backup changed during analysis")
    files = [{name: sha(segment / name) for name in ("attempt.json", "segment.trr")} for segment in segments]
    result = {"schema_version": 1, "kind": "phase6-engineering-backbone-rmsd", "screen_eligible": False,
            "model": model, "source_cell": read(first / "cell.json")["source_cell"],
            "chain": native_receipt, "terminal_record_sha256": terminal_pin, "segments": files,
            "reference_step": measurements["frames"][0]["step"], "measurements": measurements,
            "implementation_sha256": {"coordinate_reader": reader_pin, "phase5_worker": sha(worker),
                                      "protocol": sha(PROTOCOL), **{p: sha(ROOT / "scripts" / p) for p in
                                      ("phase6_core.py","study_attempt.py","study_backup.py","phase5_membrane_preflight.py","phase2.py")}}}

    if secondary:
        result.update(schema_version=2, kind="phase6-engineering-structural-observables", secondary_mapping=mapping)
        result["implementation_sha256"].update(secondary_protocol=sha(SECONDARY_PROTOCOL),
                                               site_mapper=sha(ROOT / "scripts/phase6_sites.py"))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backup", type=Path)
    parser.add_argument("--record-sha256", required=True)
    parser.add_argument("--model-start", type=int, choices=(41001,41002), required=True)
    parser.add_argument("--worker", type=Path, required=True, help="trusted Phase 5 worker matching the recorded build")
    parser.add_argument("--reader", type=Path, required=True, help="locally built study_core_rmsd executable")
    parser.add_argument("--secondary", action="store_true", help="include the v1 secondary measurements")
    args = parser.parse_args()
    try:
        result = analyze(args.backup, args.record_sha256, args.model_start, args.worker, args.reader, args.secondary)
        print(json.dumps(result, allow_nan=False))
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as exc:
        print(json.dumps({"status":"error","error":str(exc)}))
        sys.exit(1)
