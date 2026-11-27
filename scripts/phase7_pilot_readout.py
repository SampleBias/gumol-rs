#!/usr/bin/env python3
"""Read temperatures, constraints and observed worker timings from a verified engineering backup."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

from phase7_recovery_inventory import pinned_record
from study_attempt import TIMESTEP_FS, completed_record, load_json, require, sha
from study_backup import backup_segments, verify_backup


# Phase 1 working protocol v0.2 and approval v0.3 specify the post-equilibration NVT schedule.
PILOT_DURATION_FS = 1_000_000
PILOT_TIMESTEP_FS = 2
PILOT_FRAME_SPACING_FS = 10_000


def pilot_schedule_coverage(spec, end, frames):
    timestep = TIMESTEP_FS[spec["profile"]]
    cadence_fs = timestep * spec["frame_every"]
    require(frames == end // spec["frame_every"], "frame counts differ from the verified schedule")
    matches = (spec["ensemble"] == "nvt" and timestep == PILOT_TIMESTEP_FS
               and cadence_fs == PILOT_FRAME_SPACING_FS and spec["total_steps"] * timestep == PILOT_DURATION_FS)
    planned_frames = PILOT_DURATION_FS // PILOT_FRAME_SPACING_FS
    return {
        "planned_duration_fs": PILOT_DURATION_FS, "planned_frames": planned_frames,
        "observed_duration_fs": end * timestep, "observed_frames": frames,
        "observed_frame_spacing_fs": cadence_fs, "matches_planned_schedule": matches,
        "covers_full_pilot_schedule": matches and end * timestep == PILOT_DURATION_FS and frames == planned_frames,
    }


def add_loop_profile(native, sections):
    profile = native["step_loop_profile"]
    timing = native.get("timing_seconds")
    require(isinstance(timing, dict) and isinstance(profile, dict)
            and set(profile) == {"sections", "unattributed_seconds"}
            and isinstance(profile["sections"], dict), "invalid step-loop profile")
    remaining = profile["unattributed_seconds"]
    require(type(remaining) in (int, float) and math.isfinite(remaining) and remaining >= 0,
            "invalid unattributed time")
    durations = [remaining]
    for name, section in profile["sections"].items():
        require(isinstance(section, dict) and set(section) == {"calls", "seconds"},
                "invalid timing section")
        calls, seconds = section["calls"], section["seconds"]
        require(type(calls) is int and calls > 0 and type(seconds) in (int, float)
                and math.isfinite(seconds) and seconds >= 0, "invalid section measurement")
        total = sections.setdefault(name, {"calls": 0, "seconds": 0.0})
        total["calls"] += calls
        total["seconds"] += seconds
        durations.append(seconds)
    require(math.isclose(math.fsum(durations), timing["step_loop"], rel_tol=1e-12, abs_tol=1e-9),
            "timing sections do not account for the step loop")
    require(profile["sections"].get("trajectory_write", {}).get("calls") == native["frames"]
            and profile["sections"].get("constraint_monitor", {}).get("calls") == native["end"] - native["start"],
            "profile counts differ from recorded steps or frames")
    return remaining


def readout(backup, terminal_pin, monitor):
    receipt = verify_backup(backup, terminal_pin)
    paths = backup_segments(backup, terminal_pin)
    segments = []
    native_timings = []
    wall_times = []
    peak_rss = []
    profile_sections = {}
    unattributed = []
    frame_counts = []
    pin = terminal_pin
    for path in reversed(paths):
        record = completed_record(path, pin)
        files = record["files"]
        native, _ = pinned_record(path / "native.json", files["native.json"]["sha256"])
        require((native["start"], native["end"]) == (record["start"], record["end"])
                and type(native["frames"]) is int and native["frames"] >= 0,
                "native frame receipt differs from segment record")
        frame_counts.append((record["end"] - record["start"], native["frames"]))
        use = record["resource_use"]
        wall = use["wall_seconds"]
        require(use["exit_code"] == 0 and use["timed_out"] is False
                and type(wall) in (int, float) and math.isfinite(wall) and wall > 0
                and type(use["peak_rss_KiB"]) is int and use["peak_rss_KiB"] > 0,
                "invalid worker resource record")
        wall_times.append(wall)
        peak_rss.append(use["peak_rss_KiB"])
        if "timing_seconds" in native:
            timing = native["timing_seconds"]
            require(isinstance(timing, dict) and set(timing) == {"setup", "step_loop", "finalize"}
                    and all(type(x) in (int, float) and math.isfinite(x) and x >= 0 for x in timing.values())
                    and timing["step_loop"] > 0 and math.fsum(timing.values()) <= wall,
                    "invalid native timing breakdown")
            native_timings.append(timing)
        if "step_loop_profile" in native:
            unattributed.append(add_loop_profile(native, profile_sections))
        segments.append({"end": record["end"], "samples": str(path / "samples.jsonl"),
                         "sha256": files["samples.jsonl"]["sha256"]})
        pin = record["parent"]["record_sha256"] if record["parent"] else None
    spec, _ = pinned_record(paths[0] / "spec.json", record["spec_sha256"])
    require(all(steps == count * spec["frame_every"] for steps, count in frame_counts),
            "segment frame count differs from the verified schedule")
    coverage = pilot_schedule_coverage(spec, receipt["end"], sum(count for _, count in frame_counts))
    timestep = TIMESTEP_FS[spec["profile"]]
    monitor = monitor.resolve(strict=True)
    monitor_pin = sha(monitor)
    request = {"segments": list(reversed(segments)), "timestep_fs": timestep, "target_k": spec["temperature_k"]}
    result = subprocess.run([monitor], input=json.dumps(request).encode(), capture_output=True)
    require(result.returncode == 0, result.stderr.decode(errors="replace").strip() or "pilot monitor failed")
    diagnostics = load_json(result.stdout)
    require(sha(monitor) == monitor_pin and diagnostics["kind"] == "phase7-engineering-monitor-v1"
            and diagnostics["steps"] == receipt["end"] and diagnostics["timestep_fs"] == timestep
            and diagnostics["temperature_target_K"] == spec["temperature_k"], "pilot monitor or output differs")
    measured_ns = receipt["end"] * timestep / 1_000_000
    wall = math.fsum(wall_times)
    totals = None
    if len(native_timings) == len(paths):
        totals = {k: math.fsum(t[k] for t in native_timings) for k in ("setup", "step_loop", "finalize")}
    report = {
        "kind": "phase7-engineering-readout-v1", "qualified_study_pilot": False,
        "pilot_schedule": coverage,
        "backup": receipt, "spec_sha256": record["spec_sha256"], "monitor_sha256": monitor_pin,
        "protein": spec["protein"], "backend": spec["backend"], "ensemble": spec["ensemble"],
        "temperature_target_K": spec["temperature_k"], "replicate_seed": spec["replicate_seed"],
        "diagnostics": diagnostics, "integrated_ns": measured_ns, "peak_worker_rss_KiB": max(peak_rss),
        "summed_worker_wall_seconds": wall, "worker_ns_per_day": measured_ns * 86400 / wall,
        "timed_segments": len(native_timings), "native_seconds": totals,
        "step_loop_ns_per_day": measured_ns * 86400 / totals["step_loop"] if totals else None,
    }
    if unattributed:
        report["profiled_segments"] = len(unattributed)
        report["step_loop_profile"] = ({"sections": profile_sections,
                                        "unattributed_seconds": math.fsum(unattributed)}
                                       if len(unattributed) == len(paths) else None)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backup", type=Path)
    parser.add_argument("--record-sha256", required=True)
    parser.add_argument("--monitor", type=Path, required=True)
    args = parser.parse_args()
    try:
        print(json.dumps(readout(args.backup, args.record_sha256, args.monitor), indent=2, allow_nan=False))
    except (OSError, ValueError, KeyError, TypeError) as error:
        sys.exit(str(error))
