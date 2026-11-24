#!/usr/bin/env python3
"""Publish, verify and restore a Phase 5 checkpoint chain using its terminal record pin."""
import argparse
import json
from pathlib import Path
import stat
import sys

from study_attempt import (OUTPUT, STATIC, chain, completed_record, integer, publish,
                           read, require, snapshot, sync_dir)


def backup_segments(backup, pin):
    manifest = backup / "chain.json"
    require(stat.S_ISREG(manifest.lstat().st_mode), "expected a regular backup manifest")
    data = read(manifest)
    entries = {p.name for p in backup.iterdir()}
    count = len(entries) - 1
    require(isinstance(data, dict) and integer(count, 1, 2**31 - 1)
            and integer(data.get("schema_version"), 1, 1) and type(data.get("segments")) is int
            and data == {"schema_version": 1, "segments": count, "terminal_record_sha256": pin},
            "backup manifest, segment count or terminal pin differs")
    segments = [backup / f"segment-{i}" for i in range(1, count + 1)]
    require(entries == {"chain.json", *(p.name for p in segments)}
            and all(stat.S_ISDIR(p.lstat().st_mode) for p in segments), "backup segment inventory differs")
    return segments


def verify_backup(backup, pin):
    segments = backup_segments(backup, pin)
    result = chain(segments, pin, None)
    for path in segments:
        expected = set(read(path / "attempt.json")["files"]) | {"attempt.json"}
        require({p.name for p in path.iterdir()} == expected, "unexpected backup segment contents")
    return {**result, "schema_version": 1, "verification": "record-and-artifact-integrity",
            "terminal_record_sha256": pin}


def copy_segment(source, target, pin):
    record = completed_record(source, pin)
    files = record["files"]
    expected = STATIC | OUTPUT | ({"parent.checkpoint"} if record["start"] else set())
    require(set(files) == expected, "unexpected segment artifacts")
    target.mkdir(mode=0o700)
    for name in sorted(expected):
        require(stat.S_ISREG((source / name).lstat().st_mode), "expected a regular segment artifact")
        snapshot(source / name, target / name, files[name]["sha256"])
    snapshot(source / "attempt.json", target / "attempt.json", pin)
    sync_dir(target)
    return record


def copy_chain(sources, destination, pin):
    require(sources, "empty segment chain")
    dest = destination.absolute()
    resolved = dest.resolve()
    for path in sources:
        source = path.resolve(strict=True)
        require(not resolved.is_relative_to(source) and not source.is_relative_to(resolved),
                "source and destination must be separate")
    dest.mkdir(mode=0o700)
    sync_dir(dest.parent)
    current_pin = pin
    # Walk from the pinned child so each parent record is checked before its file inventory is used.
    for index in reversed(range(len(sources))):
        record = copy_segment(sources[index], dest / f"segment-{index + 1}", current_pin)
        current_pin = record["parent"]["record_sha256"] if record["parent"] else None
    targets = [dest / f"segment-{i}" for i in range(1, len(sources) + 1)]
    result = chain(targets, pin, None)
    # A partial copy has no published manifest. A retry uses a new destination.
    publish(dest / "chain.json", {"schema_version": 1, "segments": len(targets), "terminal_record_sha256": pin})
    return {**result, "schema_version": 1, "verification": "record-and-artifact-integrity",
            "terminal_record_sha256": pin}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    create = sub.add_parser("create", help="copy the ordered segment chain into a fresh directory")
    create.add_argument("destination", type=Path)
    create.add_argument("segments", type=Path, nargs="+")
    verify = sub.add_parser("verify", help="check a published backup without executing the saved worker")
    verify.add_argument("backup", type=Path)
    restore = sub.add_parser("restore", help="verify a backup and publish its segments in a fresh directory")
    restore.add_argument("backup", type=Path)
    restore.add_argument("destination", type=Path)
    for command in (create, verify, restore):
        command.add_argument("--record-sha256", required=True)
    args = parser.parse_args()
    pin = args.record_sha256
    if args.command == "verify":
        return verify_backup(args.backup, pin)
    if args.command == "restore":
        require(not args.destination.resolve().is_relative_to(args.backup.resolve()),
                "cannot restore inside the source backup")
        verify_backup(args.backup, pin)
        return copy_chain(backup_segments(args.backup, pin), args.destination, pin)
    return copy_chain(args.segments, args.destination, pin)


if __name__ == "__main__":
    try:
        print(json.dumps(main(), allow_nan=False))
    except (OSError, ValueError, KeyError, TypeError) as error:
        print(json.dumps({"status": "error", "error": str(error)}))
        sys.exit(1)
