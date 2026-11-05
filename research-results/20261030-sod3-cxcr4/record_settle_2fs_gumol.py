#!/usr/bin/env python3
"""Record the prespecified synthetic 2 fs Gumol/GROMACS comparison."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
STUDY = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="new JSON file; must not exist")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    command = ["cargo", "test", "-p", "gumol", "--test", "constraint-pressure-reference",
               "forced_settle_2fs_trajectory_matches_gromacs", "--", "--nocapture"]
    result = subprocess.run(command, cwd=ROOT, text=True, capture_output=True, timeout=120)
    output = result.stdout + "\n" + result.stderr
    if result.returncode:
        raise RuntimeError(f"Gumol 2 fs comparison failed:\n{output[-4000:]}")
    measured = re.search(r"2 fs max position error:\s*([\d.eE+-]+) Å; max velocity error:\s*([\d.eE+-]+) Å/fs", output)
    binary = re.search(r"Running tests/constraint-pressure-reference\.rs \(([^)]+)\)", output)
    if not measured or not binary:
        raise ValueError("test output did not identify its measurements and executable")
    files = [ROOT / "tests/constraint-pressure-reference.rs", ROOT / "gumol-sim/src/md/constraints.rs",
             ROOT / "gumol-sim/src/md/integrators.rs", ROOT / "gumol-core/src/sys/system.rs",
             ROOT / "Cargo.lock", STUDY / "gates/20261105/dispersion/settle-lj-2fs-reference.json",
             STUDY / "gates/20261105/dispersion/SETTLE_TWOFS_PROTOCOL.md"]
    record = {"scope": "Synthetic forced-water 2 fs trajectory; not production validation",
              "command": command, "steps": 100, "sampled_frames": 11, "duration_ps": 0.2,
              "position_max_difference_A": float(measured[1]),
              "velocity_max_difference_A_fs": float(measured[2]),
              "prespecified_position_limit_A": 1e-5, "prespecified_velocity_limit_A_fs": 1e-6,
              "test_binary_sha256": sha(ROOT / binary[1]),
              "source_sha256": {str(path.relative_to(ROOT)): sha(path) for path in files},
              "rustc_version": subprocess.run(["rustc", "--version"], text=True, capture_output=True, check=True).stdout.strip(),
              "limitations": "short synthetic fixed-cell run, no thermostat, long-range electrostatics or barostat; no pressure comparison"}
    with args.output.open("x") as handle:
        json.dump(record, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps(record, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
