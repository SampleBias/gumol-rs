#!/usr/bin/env python3
"""Read a digest-pinned, fixed-cell post-equilibration screen from ordered segment files."""
import argparse
import csv
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from phase6_sites import PROTOCOL, ROOT, resolve
from study_attempt import digest, load_json, require, sha

MATRIX = ROOT / "docs/study-readiness/study-matrix-v0.1.csv"
MATRIX_PIN = "80f74969186f732d765960531404c585cc7e1268aebc4a9c7a777c869de9c5b0"


def pinned(base, entry, dest):
    require(set(entry) == {"path", "sha256"} and re.fullmatch("[a-f0-9]{64}", entry["sha256"]),
            "expected a file path and SHA-256 pin")
    path = base / entry["path"]
    shutil.copyfile(path, dest)
    require(sha(dest) == entry["sha256"], f"file digest differs for {path}")


def read_screen(manifest, pin, reader, panel=None):
    raw = manifest.read_bytes()
    require(digest(raw) == pin, "screen manifest digest differs")
    m = load_json(raw)
    rehearsal = m["kind"] == "phase6-screen-rehearsal-v1"
    require((rehearsal or m["kind"] == "phase6-post-equilibration-screen-v1") and m["ensemble"] == "fixed-cell-nvt"
            and m["timestep_fs"] == 2 and m["frame_every"] == 5000
            and m["matrix_sha256"] == sha(MATRIX) == MATRIX_PIN, "unsupported screen protocol")
    cell = m["cell"]
    require(type(cell["replicate"]) is int and set(cell) == {"protein","construct","temperature_K","replicate"},
            "invalid screen identity")
    with MATRIX.open() as stream:
        matches = [r for r in csv.DictReader(stream) if r["stage"] == "screen"
                   and all(str(cell[k]) == r[k] for k in cell)]
    require(len(matches) == 1, "unknown screen cell")
    for seed in ("velocity_seed","thermostat_seed"):
        require(type(m[seed]) is int and m[seed] == int(matches[0][seed]), "random stream differs from the screen matrix")
    model = f'{cell["protein"]}_{cell["construct"]}'
    if cell["protein"] == "SOD3" and cell["construct"] != "reference":
        model += "_mature"
    mapping = resolve(model,m.get("model_start"),panel)
    require(m["topology"]["sha256"] == mapping["topology_sha256"] and
            m["selection"]["sha256"] == mapping["selection_sha256"], "screen model or selection differs")
    base = manifest.parent
    reader = reader.resolve(strict=True)
    reader_pin = sha(reader)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        first = work / "0"
        first.mkdir()
        for role, filename in (("topology","system.prmtop"),("coordinates","system.inpcrd"),("selection","selections")):
            pinned(base,m[role],first/filename)
        pinned(base,m["equilibration"],work/"equilibration.json")
        eq = load_json((work/"equilibration.json").read_bytes())
        require(eq["kind"] == ("phase6-synthetic-origin-v1" if rehearsal else "phase6-equilibration-release-v1") and eq["cell"] == cell and
                eq["coordinates_sha256"] == m["coordinates"]["sha256"] and eq["topology_sha256"] == mapping["topology_sha256"]
                and eq["accepted"] is True, "equilibration record does not release this cell and model")
        args = [reader,"5000","2"]
        if mapping["anchors"]:
            (work/"anchors.json").write_text(json.dumps(mapping["anchors"]))
            args += ["--sod3-anchors", work/"anchors.json"]
        (work/"sites.json").write_text(json.dumps(mapping["sites"]))
        args += ["--secondary",work/"sites.json"]
        end = 0
        parent = None
        require(0 < len(m["segments"]) <= 2000, "invalid screen segment count")
        for i, segment in enumerate(m["segments"]):
            path = work / str(i)
            path.mkdir(exist_ok=True)
            pinned(base,segment["record"],path/"attempt.json")
            record = load_json((path/"attempt.json").read_bytes())
            require(record["kind"] == ("phase6-synthetic-segment-v1" if rehearsal else "phase6-screen-segment-v1") and record["cell"] == cell and
                    record["equilibration_sha256"] == m["equilibration"]["sha256"] and record["previous_record_sha256"] == parent and
                    record["trr_sha256"] == segment["trr"]["sha256"] and
                    type(record["start"]) is int and record["start"] == end and
                    type(record["end"]) is int and end < record["end"] <= 10_000_000 and
                    record["end"] % 5000 == 0, "wrong screen segment lineage or schedule")
            pinned(base,segment["trr"],path/"segment.trr")
            end = record["end"]
            parent = segment["record"]["sha256"]
            args.append(path)
        require(end == 10_000_000, "incomplete 20 ns recording")
        proc = subprocess.run(args, capture_output=True)
        require(proc.returncode == 0, proc.stderr.decode(errors="replace") or "screen reader failed")
        measurements = load_json(proc.stdout)
    require(len(measurements["frames"]) == measurements["secondary"]["frames"] == 2000 and
            measurements["selected_atoms"] == (592 if cell["protein"]=="CXCR4" else 2624) and
            sha(reader) == reader_pin, "screen result dimensions or reader changed")
    return dict(kind="phase6-measured-rehearsal-v1" if rehearsal else "phase6-measured-screen-v1", cell=cell, manifest_sha256=pin, source=m,
                mapping=mapping, measurements=measurements, protocol_sha256=sha(PROTOCOL),
                matrix_sha256=MATRIX_PIN, reader_sha256=reader_pin, adapter_sha256=sha(Path(__file__)),
                site_mapper_sha256=sha(ROOT/"scripts/phase6_sites.py"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--reader", type=Path, required=True)
    parser.add_argument("--panel", type=Path, help="rebuild SOD3 site mappings from a local Phase 3 panel")
    args = parser.parse_args()
    try:
        print(json.dumps(read_screen(args.manifest,args.sha256,args.reader,args.panel),allow_nan=False))
    except (OSError,ValueError,KeyError,TypeError) as exc:
        sys.exit(str(exc))
