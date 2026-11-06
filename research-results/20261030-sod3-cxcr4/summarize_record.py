#!/usr/bin/env python3
"""Summarize an isolated smoke run's recorded analysis report."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import sys

from summarize_trajectory import summarize


def _object_without_duplicates(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _verify_file(entry, key, allowed_dir):
    if not isinstance(entry, dict):
        raise ValueError("invalid file record")
    path = Path(entry[key]).resolve(strict=True)
    if path.parent != allowed_dir.resolve(strict=True):
        raise ValueError(f"recorded file outside expected directory: {path}")
    expected = entry.get("sha256")
    size = entry.get("size")
    if not isinstance(expected, str) or not re.fullmatch(r"[0-9a-f]{64}", expected):
        raise ValueError("invalid file digest")
    if type(size) is not int or size < 0:
        raise ValueError("invalid file size")
    digest = hashlib.sha256()
    actual_size = 0
    with path.open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            digest.update(chunk)
            actual_size += len(chunk)
    if actual_size != size or digest.hexdigest() != expected:
        raise ValueError(f"recorded file changed: {path}")
    return path


def summarize_record(record_path, output_name, start_ps, terminal_start_ps, end_ps):
    record_path = record_path.resolve(strict=True)
    raw = record_path.read_bytes()
    record = json.loads(raw, object_pairs_hook=_object_without_duplicates)
    if not isinstance(record, dict) or type(record.get("schema_version")) is not int or record["schema_version"] != 1:
        raise ValueError("unsupported run record schema")
    if record.get("state") != "completed" or record.get("kind") != "smoke":
        raise ValueError("run record is not a completed smoke attempt")
    requested, completed = record.get("requested_steps"), record.get("completed_steps")
    if type(requested) is not int or requested <= 0 or type(completed) is not int or completed != requested:
        raise ValueError("run record does not confirm all requested steps")
    duration = record.get("physical_time_fs")
    if isinstance(duration, bool) or not isinstance(duration, (int, float)) or not math.isfinite(duration) or duration <= 0:
        raise ValueError("run record lacks a finite positive physical duration")
    if Path(output_name).name != output_name or output_name in ("", ".", ".."):
        raise ValueError("analysis output must be a plain filename")
    inputs = record.get("inputs")
    if not isinstance(inputs, list) or not inputs:
        raise ValueError("run record lacks input snapshots")
    attempt = record_path.parent
    for entry in inputs:
        _verify_file(entry, "snapshot", attempt / "inputs")
    _verify_file(record["generated_input"], "path", attempt / "inputs")
    outputs = record.get("outputs")
    if not isinstance(outputs, list):
        raise ValueError("run record lacks outputs")
    matches = [item for item in outputs if isinstance(item, dict) and isinstance(item.get("path"), str)
               and Path(item["path"]).name == output_name]
    if len(matches) != 1 or not isinstance(matches[0].get("type"), str) or matches[0]["type"].lower() != "analysis":
        raise ValueError("record must contain exactly one matching analysis output")
    report_path = _verify_file(matches[0], "path", attempt / "outputs")
    result = summarize(report_path, start_ps, terminal_start_ps, end_ps)
    if result["source_sha256"] != matches[0]["sha256"]:
        raise ValueError("analysis report changed while being summarized")
    result["run_provenance"] = {
        "record": str(record_path),
        "record_sha256": hashlib.sha256(raw).hexdigest(),
        "record_schema_version": 1,
        "run_id": record.get("run_id"),
        "attempt_id": record.get("attempt_id"),
        "kind": "smoke",
        "requested_steps": requested,
        "completed_steps": completed,
        "physical_time_fs": duration,
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("analysis_output", help="plain filename from the recorded outputs")
    parser.add_argument("--start-ps", type=float, required=True)
    parser.add_argument("--terminal-start-ps", type=float, required=True)
    parser.add_argument("--end-ps", type=float, required=True)
    args = parser.parse_args()
    try:
        result = summarize_record(args.record, args.analysis_output, args.start_ps, args.terminal_start_ps, args.end_ps)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (OSError, UnicodeError, ValueError, OverflowError, statistics.StatisticsError, KeyError, TypeError) as error:
        print(f"run summary: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
