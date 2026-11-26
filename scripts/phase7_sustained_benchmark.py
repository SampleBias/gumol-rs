#!/usr/bin/env python3
"""Measure two successive 10 ps engineering segments, including recovery and readback."""
import argparse
import json
from pathlib import Path
import time

from phase7_pilot_readout import readout
from study_attempt import NVT_2FS_PROFILE, chain, check_spec, publish, read, require, resume, run, sha
from study_backup import backup_segments, copy_chain, verify_backup


def measure(spec_file, spec_pin, worker, monitor, out):
    spec = read(spec_file)
    check_spec(spec)
    require(sha(spec_file) == spec_pin and sha(worker) == spec["worker_sha256"], "benchmark input digest differs")
    require(spec["profile"] == NVT_2FS_PROFILE and spec["ensemble"] == "nvt"
            and spec["frame_every"] == 5000 and spec["total_steps"] == 10000,
            "benchmark requires two 10 ps NVT intervals at 2 fs")
    out.mkdir()
    first, second = out / "first", out / "second"
    started = time.monotonic()
    parent = run(argparse.Namespace(worker=worker, spec=spec_file, spec_sha256=spec_pin,
                                    attempt=first, end=5000, parent=None, parent_sha256=None))
    child = resume(argparse.Namespace(worker=worker, parent=first, parent_sha256=parent["attempt_sha256"],
                                      attempt=second, end=10000))
    pin = child["attempt_sha256"]
    print(f"Terminal attempt SHA-256 {pin}", flush=True)
    backup, restored = out / "backup", out / "restored"
    before = time.monotonic()
    copy_chain([first, second], backup, pin)
    backup_seconds = time.monotonic() - before
    before = time.monotonic()
    verify_backup(backup, pin)
    copy_chain(backup_segments(backup, pin), restored, pin)
    restore_seconds = time.monotonic() - before
    before = time.monotonic()
    require(chain(backup_segments(restored, pin), pin, worker)["run_complete"], "restored chain is incomplete")
    metrics = readout(restored, pin, monitor)
    require(metrics["timed_segments"] == 2 and metrics["integrated_ns"] == .02, "missing benchmark intervals")
    analysis_seconds = time.monotonic() - before
    intervals = []
    for directory in (first, second):
        native, attempt = read(directory / "native.json"), read(directory / "attempt.json")
        timing, use = native["timing_seconds"], attempt["resource_use"]
        require(native["frames"] == 1, "expected one trajectory frame per interval")
        intervals.append({"start": native["start"], "end": native["end"], "native_seconds": timing,
                          "worker_wall_seconds": use["wall_seconds"], "peak_worker_rss_KiB": use["peak_rss_KiB"],
                          "worker_ns_per_day": .01 * 86400 / use["wall_seconds"],
                          "host_threads": attempt["host"]["rayon_threads"], "device": native["device"]})
    sizes = {directory.name: sum(p.stat().st_size for p in directory.rglob("*") if p.is_file())
             for directory in (first, second, backup, restored)}
    report = {"spec_sha256": spec_pin, "terminal_record_sha256": pin, "protein": spec["protein"],
              "coordinate_sha256": spec["inputs"]["coordinates"]["sha256"], "backend": spec["backend"],
              "target_host": spec.get("target_host"), "temperature_k": spec["temperature_k"], "intervals": intervals,
              "logical_bytes": sizes, "backup_seconds": backup_seconds, "restore_with_verification_seconds": restore_seconds,
              "restored_readback_seconds": analysis_seconds, "total_wall_seconds": time.monotonic() - started,
              "monitor": metrics, "qualified_scientific_pilots": 0}
    publish(out / "benchmark.json", report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", type=Path)
    parser.add_argument("--spec-sha256", required=True)
    parser.add_argument("--worker", type=Path, required=True)
    parser.add_argument("--monitor", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(measure(args.spec, args.spec_sha256, args.worker, args.monitor, args.output),
                     allow_nan=False, indent=2))
