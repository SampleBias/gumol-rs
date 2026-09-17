#!/usr/bin/env python3
"""Validate the synthetic pilot matrix and report medians. No cloud API calls."""
import argparse
import json
import math
from pathlib import Path
from statistics import median


def validate_pair(cpu, gpu):
    for field in ("schema_version", "synthetic", "workload", "atoms", "steps"):
        if cpu[field] != gpu[field]:
            raise ValueError(f"CPU/GPU metadata differs: {field}")
    if cpu["schema_version"] != 1 or cpu["synthetic"] is not True:
        raise ValueError("expected synthetic probe schema 1")
    if cpu["gpu_requested"] or cpu["gpu_force_calls"] != 0:
        raise ValueError("CPU reference executed on GPU")
    if (not gpu["gpu_requested"] or gpu["gpu_force_calls"] < gpu["steps"]
            or gpu["gpu_fallback_calls"] != 0 or gpu["gpu_errors"] != 0):
        raise ValueError("GPU execution gate failed")
    for result in (cpu, gpu):
        for field in ("elapsed_ms", "total_ms", "physical_fs"):
            if not math.isfinite(result[field]) or result[field] <= 0:
                raise ValueError(f"invalid timing: {field}")
        if not math.isfinite(result["max_force_error"]):
            raise ValueError("non-finite force comparison")
    # Only for this short synthetic probe, not general physical cascades.
    for field in ("initial_energy", "final_energy", "physical_fs"):
        if not math.isclose(cpu[field], gpu[field], rel_tol=1e-8, abs_tol=1e-8):
            raise ValueError(f"CPU/GPU diagnostic mismatch: {field}")
    if cpu["frenkel_pairs"] != gpu["frenkel_pairs"]:
        raise ValueError("CPU/GPU synthetic defect counts differ")


def summarize(directory):
    rows = []
    for workload in ("lj", "cascade", "charged"):
        for atoms in (1000, 10000, 100000):
            cpu_times, gpu_times, total_ratios = [], [], []
            for repetition in (1, 2, 3):
                pair = []
                for backend in ("cpu", "gpu"):
                    path = directory / f"{workload}-{atoms}-{backend}-{repetition}.json"
                    result = json.loads(path.read_text())
                    if result["workload"] != workload or result["atoms"] != atoms:
                        raise ValueError(f"mislabeled probe: {path.name}")
                    pair.append(result)
                cpu, gpu = pair
                validate_pair(cpu, gpu)
                cpu_times.append(cpu["elapsed_ms"] / cpu["steps"])
                gpu_times.append(gpu["elapsed_ms"] / gpu["steps"])
                total_ratios.append(cpu["total_ms"] / gpu["total_ms"])
            rows.append((workload, atoms, median(cpu_times), median(gpu_times),
                         median(cpu_times) / median(gpu_times), median(total_ratios),
                         min(gpu_times), max(gpu_times)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    try:
        rows = summarize(args.results)
    except (OSError, KeyError, ValueError, TypeError, ZeroDivisionError) as error:
        parser.exit(1, f"Pilot validation failed: {error}\n")
    print("# All 27 CPU/GPU pairs passed synthetic execution/diagnostic gates.")
    print("# Total-probe speedup includes startup/warmup, not production-job speedup.")
    print("workload,atoms,cpu_ms_per_step,gpu_ms_per_step,dynamics_speedup,total_probe_speedup,gpu_min_ms,gpu_max_ms")
    for row in rows:
        print(",".join(f"{x:.6g}" if isinstance(x, float) else str(x) for x in row))


if __name__ == "__main__":
    main()
