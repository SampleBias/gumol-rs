#!/usr/bin/env python3
"""Reproduce the short CXCR4 rehearsal table from a restored archive and an external receipt."""
import argparse
import csv
import io
import json
import math
from pathlib import Path
import struct
import subprocess
import sys

import numpy as np

from phase6_core import analyze
from phase6_design import MANUSCRIPT, MANUSCRIPT_PIN, check_assignment
from study_attempt import bound_origin, canonical, digest, load_json, read, require, sha
from study_backup import backup_segments, verify_backup

CELL = dict(protein="CXCR4", construct="reference", temperature_K="310.15", replicate=1)
STEPS = (2, 4, 6, 8)
ATOMS = 266965
EVIDENCE = "Local CPU engineering rehearsal"


def trr_core(path, steps, indices):
    # The pinned worker writes single-precision XDR records with a box, positions and velocities.
    size = 120 + 24 * ATOMS
    with path.open("rb") as stream:
        for step in steps:
            record = stream.read(size)
            require(len(record) == size and struct.unpack_from(">3i", record) == (1993, 13, 12)
                    and record[12:24] == b"GMX_trn_file", "invalid native TRR record")
            header = struct.unpack_from(">13i", record, 24)
            time = struct.unpack_from(">f", record, 76)[0]
            require(header == (0, 0, 36, 0, 0, 0, 0, 12*ATOMS, 12*ATOMS, 0, ATOMS, step, 0)
                    and time == float(np.float32(step * 0.002)), "wrong TRR layout or clock")
            box = np.frombuffer(record, ">f4", 9, 84).astype(float).reshape(3, 3) * 10
            lengths = box.diagonal()
            require(np.all(lengths > 0) and np.allclose(box, np.diag(lengths), atol=1e-10, rtol=0),
                    "unsupported TRR cell")
            xyz = np.frombuffer(record, ">f4", 3*ATOMS, 120).reshape(-1, 3)[indices].astype(float) * 10
            # For this compact helical core a single minimum image is unique across all selected atoms.
            delta = xyz - xyz[0]
            core = delta - lengths * np.rint(delta / lengths)
            require(np.all(np.ptp(core, axis=0) < lengths / 2), "ambiguous compact-core image")
            yield step, time, core
        require(not stream.read(1), "extra TRR frame or trailing bytes")


def svd_rmsd(reference, moving):
    target = reference - reference.mean(axis=0)
    mobile = moving - moving.mean(axis=0)
    left, _, right = np.linalg.svd(mobile.T @ target)
    left[:, -1] *= np.sign(np.linalg.det(left @ right))
    return float(np.sqrt(np.square(mobile @ left @ right - target).sum() / len(target)))


def independent_fit(segments, frames):
    indices = np.loadtxt(segments[0] / "selections", dtype=int, ndmin=1) - 1
    require(len(indices) == len(np.unique(indices)) == 592 and np.all((0 <= indices) & (indices < ATOMS)),
            "invalid core selection")
    coordinates = (frame for i, segment in enumerate(segments)
                   for frame in trr_core(segment / "segment.trr", STEPS[2*i:2*i+2], indices))
    reference = None
    comparisons = []
    for (step, time, xyz), frame in zip(coordinates, frames, strict=True):
        if reference is None:
            reference = xyz
        expected = svd_rmsd(reference, xyz)
        difference = abs(frame["rmsd_angstrom"] - expected)
        require(step == frame["step"] and time == frame["time_ps"] and difference <= 0.01,
                "independent RMSD or frame identity differs")
        comparisons.append(dict(step=step, rmsd_angstrom=expected, absolute_difference_angstrom=difference))
    require(max(row["rmsd_angstrom"] for row in comparisons) > 0.01, "rehearsal movement below comparison tolerance")
    return comparisons


def replay(restored, custody_path, pin, tools):
    raw = custody_path.read_bytes()
    require(digest(raw) == pin, "custody digest differs")
    custody = load_json(raw)
    require(custody["kind"] == "phase8-cxcr4-rehearsal-custody-v1", "wrong custody record")
    build = custody["build"]
    worker, reader = tools / "study_segment", tools / "study_core_rmsd"
    require(sha(worker) == build["worker_sha256"] and sha(reader) == build["reader_sha256"],
            "worker or reader differs from pinned build")
    terminal = custody["terminal_record_sha256"]
    observation = analyze(restored, terminal, 41001, worker, reader, origin_pin=custody["origin_sha256"])
    segments = backup_segments(restored, terminal)
    spec = read(segments[0] / "spec.json")
    origin = bound_origin(spec)
    require(sha(segments[0] / "spec.json") == custody["spec_sha256"]
            and spec["purpose"] == "engineering" and spec["backend"] == "cpu" and spec["stage"] == "screen"
            and spec["profile"] == "phase5-engineering-nvt-2fs-v1" and spec["ensemble"] == "nvt"
            and spec["inputs"]["matrix"]["sha256"] == MANUSCRIPT_PIN
            and spec["frame_every"] == 2 and spec["total_steps"] == 8
            and origin["kind"] == "phase6-synthetic-origin-v1" and origin["cell"] == CELL
            and origin["model_start"] == 41001 and observation["screen_eligible"] is False,
            "restored specification differs from manuscript rehearsal")
    check_assignment(origin, CELL, MANUSCRIPT)
    check_assignment(dict(matrix_sha256=spec["inputs"]["matrix"]["sha256"], **observation["source_cell"]), CELL, MANUSCRIPT)
    native = read(segments[0] / "native.json")
    require(native["build"]["pme"] is True and native["build"]["gpu"] is False and native["device"] is None,
            "expected native CPU build with PME")
    details = observation["segments"]
    require([(s["start"], s["end"]) for s in details] == [(0, 4), (4, 8)], "wrong restart boundaries")
    measures = observation["measurements"]
    frames = measures["frames"]
    require(observation["reference_step"] == 2 and measures["atoms"] == ATOMS and measures["selected_atoms"] == 592
            and [f["step"] for f in frames] == list(STEPS)
            and digest(canonical(measures)) == custody["control_measurements_sha256"],
            "restored measurements differ from uninterrupted control")
    checks = independent_fit(segments, frames)
    require(verify_backup(restored, terminal)["run_complete"] and sha(reader) == build["reader_sha256"],
            "inputs changed during independent readback")
    return dict(kind="phase8-cxcr4-rehearsal-rmsd-v1", design=MANUSCRIPT, evidence=EVIDENCE, screen_eligible=False,
                cell=CELL, model_start=41001, matrix_sha256=MANUSCRIPT_PIN, origin_sha256=custody["origin_sha256"],
                terminal_record_sha256=terminal, custody_sha256=pin, spec_sha256=custody["spec_sha256"],
                inputs_sha256=observation["model"]["inputs_sha256"], implementation_sha256=observation["implementation_sha256"],
                numpy_version=np.__version__, selected_atoms=measures["selected_atoms"], atoms=ATOMS, reference_step=2,
                velocity_seed=origin["velocity_seed"], thermostat_seed=origin["thermostat_seed"], native_build=native["build"],
                segments=details, frames=frames, mean_angstrom=math.fsum(f["rmsd_angstrom"] for f in frames)/len(frames),
                independent_fit=checks, control_measurements_sha256=digest(canonical(measures)))


def csv_table(result):
    output = io.StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(["protein","construct","temperature_K","replicate","evidence","screen_eligible","custody_sha256",
                     "statistic","step","time_ps","rmsd_angstrom"])
    prefix = [result["cell"][k] for k in ("protein","construct","temperature_K","replicate")]
    prefix.extend((result["evidence"], "false", result["custody_sha256"]))
    for frame in result["frames"]:
        writer.writerow([*prefix, "frame", frame["step"], frame["time_ps"], frame["rmsd_angstrom"]])
    writer.writerow([*prefix, "mean", "", "", result["mean_angstrom"]])
    return output.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("restored", type=Path)
    parser.add_argument("custody", type=Path)
    parser.add_argument("--sha256", required=True, help="externally retained SHA-256 of the custody receipt")
    parser.add_argument("--bin-dir", type=Path, required=True)
    parser.add_argument("--format", choices=("json", "csv"), default="json")
    args = parser.parse_args()
    try:
        result = replay(args.restored, args.custody, args.sha256, args.bin_dir)
        sys.stdout.write(csv_table(result) if args.format == "csv" else canonical(result).decode())
    except (OSError, ValueError, KeyError, TypeError, subprocess.CalledProcessError) as error:
        print(json.dumps({"status":"error", "error":str(error)}))
        sys.exit(1)
