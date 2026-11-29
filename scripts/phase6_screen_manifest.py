#!/usr/bin/env python3
"""Assemble a Phase 6 screen manifest from a pinned origin and an ordered, pinned segment chain."""
import argparse
import json
import os
from pathlib import Path
import sys
import tempfile

from phase6_design import DESIGNS, LEGACY, design_option, screen_streams
from phase6_screen import check_origin, check_segment, screen_mapping
from study_attempt import canonical, digest, load_json, require, sha


def assemble(output, origin, origin_pin, terminal_pin, topology, coordinates, selection, segments, model_start=None, design=LEGACY):
    require(0 < len(segments) <= 2000, "expected one to 2000 segment pairs")
    require(not os.path.lexists(output), "manifest destination already exists")
    origin_bytes = origin.read_bytes()
    require(digest(origin_bytes) == origin_pin, "equilibration record digest differs")
    eq = load_json(origin_bytes)
    rehearsal = eq.get("kind") == "phase6-synthetic-origin-v1"
    require(rehearsal or eq.get("kind") == "phase6-equilibration-release-v1", "unsupported origin kind")

    def entry(path, pin):
        return {"path": os.path.relpath(path.parent.resolve() / path.name, output.parent.resolve()), "sha256": pin}

    cell = eq["cell"]
    manifest = {"kind": "phase6-screen-rehearsal-v1" if rehearsal else "phase6-post-equilibration-screen-v1",
                "cell": cell, "ensemble": "fixed-cell-nvt", "frame_every": 5000, "timestep_fs": 2,
                "matrix_sha256": DESIGNS[design][1], **screen_streams(cell, design), "equilibration": entry(origin, origin_pin),
                "segments": []}
    if model_start is None:
        model_start = eq.get("model_start")
    if model_start is not None:
        require(type(model_start) is int and model_start in (41001, 41002), "unknown coordinate start")
        manifest["model_start"] = model_start
    for role, path in (("topology", topology), ("coordinates", coordinates), ("selection", selection)):
        manifest[role] = entry(path, sha(path))
    check_origin(eq, manifest, rehearsal, design)
    screen_mapping(manifest, panel=None)

    start, parent = 0, None
    for record_path, trr_path in segments:
        raw = record_path.read_bytes()
        record = load_json(raw)
        trr_pin = record["trr_sha256"]
        check_segment(record, manifest, rehearsal, trr_pin, start, parent)
        parent = digest(raw)
        manifest["segments"].append({"record": entry(record_path, parent), "trr": entry(trr_path, trr_pin)})
        start = record["end"]
    require(parent == terminal_pin, "terminal record digest differs")
    require(start == 10_000_000, "incomplete 20 ns recording")
    for (_, path), segment in zip(segments, manifest["segments"], strict=True):
        require(sha(path) == segment["trr"]["sha256"], f"trajectory digest differs for {path}")

    encoded = canonical(manifest)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        staged = Path(tmp) / "manifest.json"
        staged.write_bytes(encoded)
        os.link(staged, output)
    return {"kind": manifest["kind"], "sha256": digest(encoded), "segments": len(segments),
            "terminal_record_sha256": terminal_pin}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new manifest path")
    for role in ("origin", "topology", "coordinates", "selection"):
        parser.add_argument("--" + role, type=Path, required=True)
    parser.add_argument("--origin-sha256", required=True)
    parser.add_argument("--terminal-sha256", required=True)
    parser.add_argument("--segment", type=Path, nargs=2, metavar=("RECORD", "TRR"), required=True, action="append")
    parser.add_argument("--model-start", type=int, choices=(41001, 41002), help="CXCR4 start for a legacy origin")
    design_option(parser)
    args = parser.parse_args()
    try:
        result = assemble(args.output, args.origin, args.origin_sha256, args.terminal_sha256,
                          args.topology, args.coordinates, args.selection, args.segment, args.model_start, args.design)
        print(json.dumps(result, allow_nan=False))
    except (KeyError, TypeError, ValueError, OSError) as exc:
        sys.exit(str(exc))
