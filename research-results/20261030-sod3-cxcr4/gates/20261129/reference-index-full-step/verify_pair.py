"""Audit paired full-step timings and compare the complete trajectory outputs."""
import argparse
import json
import math
import sys
from pathlib import Path
from statistics import median

from run_pair import CONTROL_PIN, PROTOCOL, require, sha


def verify(backend, worker, results, scripts):
    sys.path.insert(0, str(scripts.resolve(strict=True)))
    from study_attempt import check_outputs
    warm, timed, order, threads = PROTOCOL[backend]
    end = warm + timed
    worker = worker.resolve(strict=True)
    receipts = []
    for number, mode in enumerate(order, 1):
        block = results / f"{number}-{mode}"
        cfg = json.loads((block / "control.json").read_bytes())
        expected = {"ensemble": "nvt", "profile": "phase5-engineering-nvt-2fs-v1",
                    "backend": backend, "frame_every": end, "temperature_k": 310.15,
                    "thermostat_seed": 180768925, "velocity_seed": 280490468}
        for key, value in expected.items():
            require(cfg[key] == value, "control differs: " + key)
        require(cfg["inputs"]["worker"] == sha(worker), "worker SHA-256 differs")
        spec = dict(cfg, inputs={"topology": {"sha256": cfg["inputs"]["topology"]}})
        native = check_outputs(block, spec, worker, 0, end)
        require(native["atoms"] == 266965 and native["constraints"] == 235151
                and native["frames"] == 1, "system or trajectory inventory differs")
        timing = native["timing_seconds"]
        t, io = timing["measured_loop_s"], timing["measured_frame_write_s"]
        require(timing["index_mode"] == mode and timing["warmup_steps"] == warm
                and timing["measured_steps"] == timed and math.isfinite(t)
                and 0 < io < t < timing["step_loop"], "invalid measured interval")
        rows = [json.loads(line) for line in (block / "samples.jsonl").read_text().splitlines()]
        mesh = native["step_loop_profile"]["sections"]["cpu_pme_mesh"]
        require(mesh["calls"] >= end and mesh["seconds"] > 0, "missing CPU mesh profile")
        receipts.append({"block": number, "index_mode": mode, "setup_s": timing["setup"],
                         "warm_and_timed_loop_s": timing["step_loop"], "timed_loop_s": t,
                         "measured_s_per_step": t / timed, "timed_frame_write_s": io,
                         "finalize_s": timing["finalize"], "whole_loop_mesh": mesh,
                         "maximum_relative_constraint_error": max(r["constraint_error"] for r in rows),
                         "last_device_counters": rows[-1]["device"], "device": native["device"],
                         "native_sha256": sha(block / "native.json"),
                         "control_sha256": sha(block / "control.json"),
                         "checkpoint_sha256": sha(block / "checkpoint.json"),
                         "frame_sha256": sha(block / "segment.trr"),
                         "samples_sha256": sha(block / "samples.jsonl")})
    equal = {key: len({b[key] for b in receipts}) == 1 for key in
             ("control_sha256", "samples_sha256", "frame_sha256", "checkpoint_sha256")}
    times = {m: median(r["measured_s_per_step"] for r in receipts if r["index_mode"] == m)
             for m in ("original", "reuse")}
    return {"backend": backend, "temperature_K": 310.15, "atoms": 266965, "constraints": 235151,
            "source_control_sha256": CONTROL_PIN, "worker_sha256": sha(worker),
            "timestep_fs": 2, "warmup_steps_per_block": warm, "timed_steps_per_block": timed,
            "rayon_threads": threads, "block_order": list(order), "primary_endpoint":
            "Warm full-step loop wall seconds per measured step, including one terminal frame per block",
            "blocks": receipts, "identical_digests": equal, "all_compared_outputs_equal": all(equal.values()),
            "median_s_per_step": times,
            "measured_percent_less_time": (1 - times["reuse"] / times["original"]) * 100,
            "qualified_scientific_pilots": 0}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("backend", choices=PROTOCOL)
    for name in ("worker", "results", "scripts"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    report = verify(args.backend, args.worker, args.results, args.scripts)
    print(json.dumps(report, indent=2, allow_nan=False))
    sys.exit(0 if report["all_compared_outputs_equal"] else 2)
