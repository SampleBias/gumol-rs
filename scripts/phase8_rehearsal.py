#!/usr/bin/env python3
"""Exercise the local CPU study workflow with the committed 342-atom water control."""
import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile

from phase5_recovery_probe import RUNNER, call, probe
from phase7_pilot_readout import readout
from study_attempt import publish, read, require, sha
from study_backup import backup_segments, copy_chain


FIXTURE = Path(__file__).resolve().parents[1] / "tests/data/phase5-recovery/water.tar.xz"
ORIGIN = FIXTURE.with_name("water-origin.json")
ORIGIN_PIN = "859fd92a68718d9116a889291a7976893639f69243baf0eaa3b6f4b9d95d771e"
ANALYSIS = Path(__file__).with_name("phase6_core.py")


def reject(command, expected):
    result = subprocess.run([sys.executable, "-B", *command], capture_output=True)
    require(result.returncode == 1 and json.loads(result.stdout) == {"status": "error", "error": expected},
            f"expected rejection for {expected}: {result.stdout!r} {result.stderr!r}")
    return expected


def substitute_waters(coordinates, alternate):
    lines = coordinates.read_bytes().splitlines(keepends=True)
    # Swap two whole water molecules in Amber's six-column, 12-character coordinate layout.
    first = b"".join(line.rstrip(b"\r\n") for line in lines[2:5])
    require(len(first) == 216, "water fixture coordinate layout differs")
    swapped = first[108:] + first[:108]
    lines[2:5] = [swapped[i:i + 72] + b"\n" for i in range(0, 216, 72)]
    alternate.write_bytes(b"".join(lines))
    require(sha(coordinates) != sha(alternate), "substitution did not change the coordinates")


def rehearse(work, binaries):
    worker, reader, monitor = [(binaries / name).resolve(strict=True) for name in
                               ("study_segment", "study_core_rmsd", "study_pilot_monitor")]
    work = work.resolve()
    work.mkdir(mode=0o700)
    with tarfile.open(FIXTURE, "r:xz") as archive:
        for name in ("water.toml", "matrix.csv", "tip3p.prmtop", "water.inpcrd"):
            (work / name).write_bytes(archive.extractfile(name).read())
    # Three bonded atoms give the structural reader a noncollinear fit on one water molecule.
    selection = work / "selection.txt"
    selection.write_text("1\n2\n3\n")
    coordinates = work / "water.inpcrd"
    spec_args = (selection, "--matrix", work / "matrix.csv", "--origin", ORIGIN, "--origin-sha256", ORIGIN_PIN,
                 "--stage", "screen", "--protein", "recovery_water", "--condition", "physiologic",
                 "--replicate-seed", "1", "--ensemble", "nvt", "--backend", "cpu",
                 "--temperature-k", "310.15", "--timestep-fs", "2", "--frame-every", "4",
                 "--total-steps", "12", "--wall-seconds", "120", "--address-space-mib", "4096",
                 "--file-limit-mib", "128")
    plan = ("specification", worker, work / "water.toml", work / "tip3p.prmtop")
    spec = call(*plan, coordinates, *spec_args)
    alternate = work / "other-start.inpcrd"
    substitute_waters(coordinates, alternate)
    rejections = {"alternate_coordinates_at_specification": reject(
        [RUNNER, *plan, alternate, *spec_args], "origin coordinates digest differs")}
    spec_file = work / "spec.json"
    publish(spec_file, spec)
    initial_bytes = coordinates.read_bytes()
    try:
        coordinates.write_bytes(alternate.read_bytes())
        failed = work / "rejected-attempt"
        rejections["alternate_coordinates_at_launch"] = reject(
            [RUNNER, "run", worker, spec_file, failed, "--spec-sha256", sha(spec_file), "--end", "4"],
            "snapshot checksum mismatch for system.inpcrd")
        require(read(failed / "attempt.json")["state"] == "failed" and not (failed / "native.json").exists(),
                "substituted coordinates reached native execution")
    finally:
        coordinates.write_bytes(initial_bytes)
    live, backup, restored = [work / name for name in ("live", "backup", "restored")]
    recovery = probe(worker, spec_file, sha(spec_file), [4], live, backup)
    require(recovery["passed"], "continuous, split or restored outputs differ")
    terminal = recovery["segment_pins"][-1]
    copy_chain(backup_segments(backup, terminal), restored, terminal)
    diagnostics = readout(restored, terminal, monitor)
    require(diagnostics["backup"]["run_complete"] and diagnostics["diagnostics"]["steps"] == 12
            and diagnostics["diagnostics"]["temperature_disposition"] == "insufficient_duration",
            "unexpected monitoring result")
    reader_pin = sha(reader)
    analysis_args = ["--record-sha256", terminal, "--worker", worker, "--reader", reader]
    origin_args = ["--origin-sha256", ORIGIN_PIN]
    measurement = json.loads(subprocess.check_output(
        [sys.executable, "-B", ANALYSIS, restored, *analysis_args, *origin_args]))
    structural = measurement["measurements"]
    first, last = measurement["segments"]
    require(measurement["model"]["origin_sha256"] == ORIGIN_PIN and measurement["screen_eligible"] is False
            and measurement["model"]["inputs_sha256"]["coordinates"] == sha(coordinates)
            and measurement["model"]["spec_sha256"] == sha(spec_file)
            and first["start"] == 0 and first["end"] == last["start"] == 4 and last["end"] == 12
            and first["parent"] is None and last["attempt.json"] == terminal
            and last["parent"] == {"record_sha256": first["attempt.json"], "checkpoint_sha256": first["checkpoint_sha256"]},
            "restored measurement does not trace to the pinned start")
    rejections["wrong_origin_at_analysis"] = reject(
        [ANALYSIS, restored, *analysis_args, "--origin-sha256", "0" * 64],
        "restored specification differs from independently supplied origin pin")
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        damaged = Path(tmp) / "restored"
        shutil.copytree(restored, damaged)
        target = damaged / "segment-1/system.inpcrd"
        target.unlink()
        shutil.copyfile(alternate, target)
        rejections["alternate_coordinates_after_restore"] = reject(
            [ANALYSIS, damaged, *analysis_args, *origin_args], "artifact identity mismatch")
    control = json.loads(subprocess.check_output([reader, "4", "2", live / "uninterrupted"]))
    frames = structural["frames"]
    require(sha(reader) == reader_pin and structural == control and structural["atoms"] == 342
            and structural["selected_atoms"] == 3 and [f["step"] for f in frames] == [4, 8, 12]
            and all(math.isclose(f["time_ps"], f["step"] * .002, rel_tol=1e-7)
                    and math.isfinite(f["rmsd_angstrom"]) for f in frames),
            "restored structural report differs from the continuous control or frame schedule")
    publish(work / "measurement.json", measurement)
    report = {"kind": "phase8-water-engineering-rehearsal-v2", "fixture_sha256": sha(FIXTURE),
              "spec_sha256": sha(spec_file), "worker_sha256": spec["worker_sha256"],
              "reader_sha256": reader_pin, "terminal_record_sha256": terminal,
              "recovery_report_sha256": sha(live / "comparison.json"), "monitoring": diagnostics,
              "origin_sha256": ORIGIN_PIN, "origin_kind": measurement["model"]["origin_kind"],
              "restored_measurements_equal_uninterrupted": structural == control,
              "restored_continuation_byte_identical": recovery["backup_continuation"]["byte_identical"],
              "measurement_sha256": sha(work / "measurement.json"), "segments": measurement["segments"],
              "coordinates_sha256": sha(coordinates), "substitute_coordinates_sha256": sha(alternate),
              "rejections": rejections, "structural": structural, "qualified_scientific_pilots": 0}
    publish(work / "rehearsal.json", report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="new directory for the inputs, attempts, backups and results")
    parser.add_argument("--bin-dir", type=Path, required=True, help="directory containing the three built examples")
    args = parser.parse_args()
    result = rehearse(args.work, args.bin_dir)
    print(json.dumps({"status": "ok", "terminal_record_sha256": result["terminal_record_sha256"]}))
