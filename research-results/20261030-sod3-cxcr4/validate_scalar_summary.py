#!/usr/bin/env python3
"""Compare the summary CLI with NumPy on a deterministic synthetic report."""

import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np


def main():
    count = 101
    lines = ["# gumol analysis", "# step time_ps linear constant oscillating mixed"]
    for index in range(count):
        time = index / 4
        values = (1.25 + 0.3 * time, -2.5, np.sin(time), 1000 + 0.2 * time + np.cos(time))
        lines.append(f"{index * 10} {time:.8f} " + " ".join(f"{v:.8f}" for v in values))
    lines.extend(["# blocks", "# synthetic block data are not used by this comparison", "# gumol analysis end"])
    report = "\n".join(lines) + "\n"
    start, terminal_start, end = 2.125, 15.125, 19.875
    with tempfile.TemporaryDirectory() as temporary:
        path = Path(temporary) / "analysis.dat"
        path.write_text(report, encoding="utf-8")
        command = [sys.executable, str(Path(__file__).with_name("summarize_trajectory.py")),
                   str(path), "--start-ps", str(start), "--terminal-start-ps", str(terminal_start),
                   "--end-ps", str(end)]
        result = json.loads(subprocess.run(command, capture_output=True, text=True, check=True).stdout)
        data = np.loadtxt(path, comments="#", max_rows=count)

    selected = data[(data[:, 1] >= start) & (data[:, 1] <= end)]
    terminal = selected[selected[:, 1] >= terminal_start]
    digest = hashlib.sha256(report.encode()).hexdigest()
    if result["source_sha256"] != digest:
        raise AssertionError("summary source hash differs from generated report")
    if result["samples"] != len(selected) or result["terminal_samples"] != len(terminal):
        raise AssertionError("summary window sample counts differ from NumPy selection")
    design = np.column_stack((selected[:, 1] - np.mean(selected[:, 1]), np.ones(len(selected))))
    differences = {}
    for column, name in enumerate(("linear", "constant", "oscillating", "mixed"), start=2):
        values = selected[:, column]
        reference = {
            "mean": np.mean(values),
            "terminal_mean": np.mean(terminal[:, column]),
            "slope_per_ps": np.linalg.lstsq(design, values, rcond=None)[0][0],
            "sample_variance": np.var(values, ddof=1),
        }
        differences[name] = {}
        for metric, expected in reference.items():
            actual = result["metrics"][name][metric]
            difference = abs(actual - float(expected))
            tolerance = 1e-10 * max(1.0, abs(float(expected)))
            if not math.isfinite(difference) or difference > tolerance:
                raise AssertionError(f"{name}.{metric}: {actual} vs {expected}; tolerance {tolerance}")
            differences[name][metric] = difference
    print(json.dumps({
        "report_sha256": digest,
        "numpy_version": np.__version__,
        "analysis_window_ps": [start, end],
        "terminal_start_ps": terminal_start,
        "samples": len(selected),
        "terminal_samples": len(terminal),
        "absolute_differences": differences,
        "tolerance": "1e-10 * max(1, abs(reference))",
    }, indent=2))


if __name__ == "__main__":
    main()
