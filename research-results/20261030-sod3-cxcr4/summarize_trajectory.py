#!/usr/bin/env python3
"""Summarize one completed Gumol scalar analysis report; see --help."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys


def load_report(path):
    """Read scalar rows only; reject missing markers, malformed rows and gaps."""
    raw = path.read_bytes()
    lines = raw.decode("utf-8").splitlines()
    if not raw.endswith(b"# gumol analysis end\n") or lines.count("# gumol analysis end") != 1:
        raise ValueError("report lacks a final analysis end marker")
    names = None
    rows = []
    reading = False
    finished = False
    blocks = False
    for line in lines:
        if line.startswith("# step time_ps"):
            if names is not None:
                raise ValueError("repeated scalar header")
            names = line.split()[3:]
            if not names or len(names) != len(set(names)):
                raise ValueError("scalar columns must have unique names")
            reading = True
        elif line.startswith("# blocks"):
            reading = False
            finished = True
            blocks = True
        elif reading and (line.startswith("# rmsf ") or line.startswith("# hbond_occupancy ")):
            reading = False
            finished = True
        elif reading and line and not line.startswith("#"):
            parts = line.split()
            if len(parts) != len(names) + 2:
                raise ValueError("malformed scalar row")
            try:
                step = int(parts[0])
                values = [float(item) for item in parts[1:]]
            except ValueError as err:
                raise ValueError("invalid scalar value") from err
            if step < 0 or values[0] < 0 or not all(math.isfinite(value) for value in values):
                raise ValueError("scalar steps and values must be finite and nonnegative where applicable")
            rows.append((step, values[0], values[1:]))
    if names is None or not finished or not blocks or len(rows) < 2:
        raise ValueError("report lacks scalar samples or final block section")
    step_interval = rows[1][0] - rows[0][0]
    if step_interval <= 0:
        raise ValueError("sample steps must increase")
    time_interval = rows[1][1] - rows[0][1]
    if time_interval <= 0:
        raise ValueError("sample times must increase")
    for previous, current in zip(rows, rows[1:]):
        if current[0] - previous[0] != step_interval:
            raise ValueError("irregular or missing sample steps")
        if not math.isclose(current[1] - previous[1], time_interval, rel_tol=1e-7, abs_tol=2e-8):
            raise ValueError("irregular or missing sample times")
    return names, rows, hashlib.sha256(raw).hexdigest()


def summarize(path, start_ps, terminal_start_ps, end_ps):
    if not all(math.isfinite(value) for value in (start_ps, terminal_start_ps, end_ps)):
        raise ValueError("window boundaries must be finite")
    if not 0 <= start_ps < terminal_start_ps < end_ps:
        raise ValueError("require 0 <= start < terminal-start < end")
    names, rows, digest = load_report(path)
    if rows[0][1] > start_ps or rows[-1][1] < end_ps:
        raise ValueError("report does not cover the requested window")
    selected = [row for row in rows if start_ps <= row[1] <= end_ps]
    terminal = [row for row in selected if row[1] >= terminal_start_ps]
    if len(selected) < 2 or len(terminal) < 2:
        raise ValueError("analysis and terminal windows each need at least two samples")
    times = [row[1] for row in selected]
    time_mean = statistics.fmean(times)
    time_ss = sum((time - time_mean) ** 2 for time in times)
    if not math.isfinite(time_ss) or time_ss <= 0:
        raise ValueError("cannot compute slope from sample times")
    metrics = {}
    for index, name in enumerate(names):
        values = [row[2][index] for row in selected]
        average = statistics.fmean(values)
        slope = sum((t - time_mean) * (v - average) for t, v in zip(times, values)) / time_ss
        metrics[name] = {
            "mean": average,
            "terminal_mean": statistics.fmean(row[2][index] for row in terminal),
            "slope_per_ps": slope,
            "sample_variance": statistics.variance(values, xbar=average),
        }
        if not all(math.isfinite(value) for value in metrics[name].values()):
            raise ValueError(f"non-finite summary for {name}")
    return {
        "schema_version": 1,
        "source": str(path),
        "source_sha256": digest,
        "window_ps_inclusive": [start_ps, end_ps],
        "terminal_start_ps_inclusive": terminal_start_ps,
        "samples": len(selected),
        "terminal_samples": len(terminal),
        "sample_interval_steps": rows[1][0] - rows[0][0],
        "sample_interval_ps": rows[1][1] - rows[0][1],
        "metrics": metrics,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("--start-ps", type=float, required=True, help="inclusive analysis start")
    parser.add_argument("--terminal-start-ps", type=float, required=True, help="inclusive terminal segment start")
    parser.add_argument("--end-ps", type=float, required=True, help="inclusive analysis end")
    args = parser.parse_args()
    try:
        result = summarize(args.report, args.start_ps, args.terminal_start_ps, args.end_ps)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (OSError, UnicodeError, ValueError, OverflowError, statistics.StatisticsError) as err:
        print(f"trajectory summary: {err}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
