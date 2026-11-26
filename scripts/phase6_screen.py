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

from phase6_sites import PROTOCOL, ROOT, archive_model, reader_options, resolve
from study_attempt import canonical, digest, load_json, require, sha

MATRIX = ROOT / "docs/study-readiness/study-matrix-v0.1.csv"
MATRIX_PIN = "80f74969186f732d765960531404c585cc7e1268aebc4a9c7a777c869de9c5b0"


def pinned(base, entry, dest):
    require(set(entry) == {"path", "sha256"} and re.fullmatch("[a-f0-9]{64}", entry["sha256"]),
            "expected a file path and SHA-256 pin")
    path = base / entry["path"]
    shutil.copyfile(path, dest)
    require(sha(dest) == entry["sha256"], f"file digest differs for {path}")


def screen_streams(cell):
    require(type(cell["replicate"]) is int and set(cell) == {"protein","construct","temperature_K","replicate"},
            "invalid screen identity")
    matrix = MATRIX.read_bytes()
    require(digest(matrix) == MATRIX_PIN, "screen matrix digest differs")
    matches = [r for r in csv.DictReader(matrix.decode().splitlines()) if r["stage"] == "screen"
               and all(r[k] == cell[k] for k in ("protein", "construct", "temperature_K"))
               and r["replicate"] == str(cell["replicate"])]
    require(len(matches) == 1, "unknown screen cell")
    return {k: int(matches[0][k]) for k in ("velocity_seed", "thermostat_seed")}


def screen_mapping(m, panel):
    cell = m["cell"]
    model = archive_model(f'{cell["protein"]}_{cell["construct"]}')
    mapping = resolve(model,m.get("model_start"),panel)
    require(m["topology"]["sha256"] == mapping["topology_sha256"] and
            m["selection"]["sha256"] == mapping["selection_sha256"], "screen model or selection differs")
    return mapping


def check_origin(eq, m, rehearsal):
    require(eq["kind"] == ("phase6-synthetic-origin-v1" if rehearsal else "phase6-equilibration-release-v1")
            and canonical(eq["cell"]) == canonical(m["cell"]) and eq["accepted"] is True
            and ("model_start" not in eq or eq["model_start"] == m.get("model_start"))
            and eq["coordinates_sha256"] == m["coordinates"]["sha256"]
            and eq["topology_sha256"] == m["topology"]["sha256"], "equilibration record does not release this cell and model")


def check_segment(record, m, rehearsal, trr_pin, start, parent):
    require(record["kind"] == ("phase6-synthetic-segment-v1" if rehearsal else "phase6-screen-segment-v1")
            and canonical(record["cell"]) == canonical(m["cell"])
            and record["equilibration_sha256"] == m["equilibration"]["sha256"]
            and record["previous_record_sha256"] == parent and record["trr_sha256"] == trr_pin
            and type(record["start"]) is int and record["start"] == start
            and type(record["end"]) is int and start < record["end"] <= 10_000_000
            and record["end"] % 5000 == 0, "wrong screen segment lineage or schedule")


def read_screen(manifest, pin, reader, panel=None):
    raw = manifest.read_bytes()
    require(digest(raw) == pin, "screen manifest digest differs")
    m = load_json(raw)
    rehearsal = m["kind"] == "phase6-screen-rehearsal-v1"
    require((rehearsal or m["kind"] == "phase6-post-equilibration-screen-v1") and m["ensemble"] == "fixed-cell-nvt"
            and m["timestep_fs"] == 2 and m["frame_every"] == 5000
            and m["matrix_sha256"] == MATRIX_PIN, "unsupported screen protocol")
    cell = m["cell"]
    for seed, expected in screen_streams(cell).items():
        require(type(m[seed]) is int and m[seed] == expected, "random stream differs from the screen matrix")
    mapping = screen_mapping(m, panel)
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
        check_origin(eq, m, rehearsal)
        args = [reader, "5000", "2", *reader_options(work, mapping, secondary=True)]
        end = 0
        parent = None
        require(0 < len(m["segments"]) <= 2000, "invalid screen segment count")
        for i, segment in enumerate(m["segments"]):
            path = work / str(i)
            path.mkdir(exist_ok=True)
            pinned(base,segment["record"],path/"attempt.json")
            record = load_json((path/"attempt.json").read_bytes())
            check_segment(record, m, rehearsal, segment["trr"]["sha256"], end, parent)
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
