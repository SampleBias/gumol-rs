"""Budget the four reference CXCR4 pilots and their required membrane windows."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
GATES = HERE.parents[1]
ROOT = HERE.parents[4]
QUAL = GATES / "20261126/phase-07-qualification"
RATE_USD_PER_HOUR = 2.75
SECONDS_PER_DAY = 86400


def data(path):
    return json.loads(path.read_bytes())


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def forecast(ns, ns_day):
    require(ns > 0 and math.isfinite(ns_day) and ns_day > 0, "invalid throughput")
    hours = 24 * ns / ns_day
    return {"ns": ns, "rate_ns_per_gpu_day": ns_day, "gpu_hours": hours,
            "gpu_days": hours / 24, "compute_usd": hours * RATE_USD_PER_HOUR}


def budget(benchmark=None, pin=None):
    matrix = ROOT / "docs/study-readiness/manuscript-matrix-v1.csv"
    accepted = data(HERE.parent / "native-cxcr4/result.json")
    require(accepted["passed"] and accepted["arms"]["physiologic"]["inputs"]["step"] == 32, "endpoint qualification missing")
    require(sha(matrix) == "b9291cdf2b5e8727dbf083aa9318e6cb8f1f9dac3e96d8e3ffc113b219fd0c9d",
            "amended matrix differs")
    with matrix.open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if (r["stage"], r["protein"], r["construct"]) ==
                ("pilot", "CXCR4", "reference")]
    require(sorted((r["temperature_K"], r["replicate"]) for r in rows) ==
            [(t, n) for t in ("310.15", "330.00") for n in ("1", "2")] and
            all(float(r["duration_ns"]) == 1.0 for r in rows), "expected four 1 ns pilots")
    heat = data(QUAL / "cxcr4-heating-return.json")
    require(heat["bounded_heating_passed"] and heat["construct"] == "CXCR4_reference-41001" and
            heat["capture"]["completed_steps"] == 2000, "unexpected reference heating receipt")
    heat_seconds_per_step = heat["timing"]["wall_seconds"] / heat["capture"]["completed_steps"]
    two_fs_projection = 2e-6 * SECONDS_PER_DAY / heat_seconds_per_step
    restart = data(QUAL / "cxcr4-rtx-ordered-restart.json")
    criteria = data(QUAL / "cxcr4-membrane-criteria-v1.json")
    window_ns = criteria["window_frames"] * criteria["cadence_ps"] / 1000
    require(window_ns == 4 and criteria["windows"] == 2 and criteria["timestep_fs"] == 1, "membrane criteria differ")
    require(sorted(a["target_k"] for a in restart["arms"]) == [310.15, 330.0], "missing NPT temperature")
    equil = {}
    for arm in restart["arms"]:
        temperature = f'{arm["target_k"]:.2f}'
        n = sum(r["temperature_K"] == temperature for r in rows)
        require(arm["restart_passed"] and arm["steps"] == 32 and n == 2, "unverified NPT rate")
        seconds = arm["uninterrupted_timings_seconds"]["step_loop"]
        ns_day = (arm["steps"] * criteria["timestep_fs"] / 1e6) * SECONDS_PER_DAY / seconds
        equil[temperature] = {**forecast(n * criteria["windows"] * window_ns, ns_day),
                              "source_steps": arm["steps"], "source_loop_seconds": seconds}
    frame_bytes = 120 + 24 * heat["capture"]["atoms"]
    result = {"scope": "reference CXCR4 two preparations at each of two temperatures",
              "usd_per_gpu_hour": RATE_USD_PER_HOUR, "pilot_rows": rows,
              "equilibration_basis": "Extrapolation of 32 native NPT steps per temperature. Step-loop timing includes a frame every four steps. The planned cadence is one per 10,000 steps. Additional equilibration may be needed.",
              "equilibration_minimum_window_workload": equil,
              "equilibration_compute_usd_at_short_run_rates": sum(t["compute_usd"] for t in equil.values()),
              "heating_wall_seconds_per_step": heat_seconds_per_step,
              "nvt_benchmark_prelaunch_projection": forecast(.02, two_fs_projection),
              "pilot_prelaunch_projection": forecast(4, two_fs_projection),
              "projection_assumption": "Transfer wall seconds/step from 1 fs heating to 2 fs NVT, including to the second temperature.",
              "trajectory_bytes": {"per_frame": frame_bytes, "four_pilots_one_copy": 400 * frame_bytes,
                                   "four_8ns_equilibrations_one_copy": 3200 * frame_bytes},
              "sustained_pilot_estimate": None}
    if benchmark is not None:
        require(pin and sha(benchmark) == pin, "benchmark receipt digest differs")
        b = data(benchmark)
        intervals, monitor = b["intervals"], b["monitor"]
        require(b["spec_sha256"] == monitor["spec_sha256"] == sha(HERE / "spec.json")
                and b["temperature_k"] == monitor["temperature_target_K"] == 310.15
                and b["protein"] == monitor["protein"] == "CXCR4_reference"
                and b["backend"] == monitor["backend"] == "strict-gpu"
                and b["target_host"] == "rtx-pro-6000" and b["coordinate_sha256"] == accepted["arms"]["physiologic"]["inputs"]["sha256"]["coordinates"]
                and [(x["start"], x["end"]) for x in intervals] == [(0, 5000), (5000, 10000)]
                and monitor["ensemble"] == "nvt" and monitor["timed_segments"] == 2
                and monitor["pilot_schedule"]["observed_frames"] == 2
                and monitor["pilot_schedule"]["observed_frame_spacing_fs"] == 10000
                and monitor["backup"]["run_complete"] and monitor["backup"]["segments"] == 2
                and monitor["backup"]["terminal_record_sha256"] == b["terminal_record_sha256"] and monitor["integrated_ns"] == .02,
                "wrong or incomplete reference benchmark")
        for interval in intervals:
            hardware = interval["device"]["hardware"]
            require("RTX PRO 6000 Blackwell" in hardware["model"] and hardware["max_atoms"] == heat["capture"]["atoms"]
                    and interval["host_threads"] == 4 and interval["worker_wall_seconds"] > 0
                    and math.isclose(interval["worker_ns_per_day"], .01 * SECONDS_PER_DAY / interval["worker_wall_seconds"]),
                    "interval hardware or timing differs")
        seconds = sum(x["worker_wall_seconds"] for x in intervals)
        rate = .02 * SECONDS_PER_DAY / seconds
        require(math.isclose(rate, monitor["worker_ns_per_day"]) and b["total_wall_seconds"] >= seconds,
                "elapsed time or measured rate differs")
        result["sustained_pilot_estimate"] = {"benchmark_sha256": pin, "worker_time": forecast(4, rate),
                "same_backup_and_readback_schedule": forecast(4, .02 * SECONDS_PER_DAY / b["total_wall_seconds"]),
                "interval_rates_ns_per_day": [x["worker_ns_per_day"] for x in intervals],
                "restart_setup_seconds": intervals[1]["native_seconds"]["setup"],
                "backup_seconds": b["backup_seconds"], "restore_seconds": b["restore_with_verification_seconds"],
                "readback_seconds": b["restored_readback_seconds"], "peak_worker_rss_KiB": monitor["peak_worker_rss_KiB"],
                "logical_bytes_for_20_ps": b["logical_bytes"],
                "scope": "310.15 K and preparation 41001 measured; the other pilot cells use this rate as a proxy."}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", type=Path)
    parser.add_argument("--sha256")
    args = parser.parse_args()
    if bool(args.benchmark) != bool(args.sha256):
        parser.error("supply both the benchmark and its expected digest")
    print(json.dumps(budget(args.benchmark, args.sha256), indent=2, allow_nan=False))
