#!/usr/bin/env python3
"""Check periodic-image invariance of controlled constrained cell scaling."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GATE = HERE / "gates/20261107/phase-02-engine"
PROTOCOL = GATE / "CELL_SCALE_IMAGE_PROTOCOL.md"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def number(value):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError("invalid non-finite or non-numeric result")
    return float(value)


def vector(value, count):
    if not isinstance(value, list) or len(value) != count:
        raise ValueError("unexpected vector shape")
    return [number(v) for v in value]


def check(output):
    if not isinstance(output, dict) or set(output) != {"schema_version", "isotropic", "semi_isotropic"} or type(output["schema_version"]) is not int or output["schema_version"] != 1:
        raise ValueError("invalid result identity")
    cases = {}
    for mode in ("isotropic", "semi_isotropic"):
        case = output[mode]
        if not isinstance(case, dict) or set(case) != {"wrapped", "translated"}:
            raise ValueError("invalid case shape")
        for key in ("wrapped", "translated"):
            if not isinstance(case[key], list) or len(case[key]) != 4:
                raise ValueError("invalid frame count")
        checks = []
        for step, (a, b) in enumerate(zip(case["wrapped"], case["translated"])):
            for frame in (a, b):
                if not isinstance(frame, dict) or set(frame) != {"step", "positions_a", "velocities_a_fs", "cell_a", "bond_a", "pressure_internal", "stress_internal"} or type(frame["step"]) is not int or frame["step"] != step:
                    raise ValueError("invalid frame identity")
                if not isinstance(frame["positions_a"], list) or len(frame["positions_a"]) != 2 or not isinstance(frame["velocities_a_fs"], list) or len(frame["velocities_a_fs"]) != 2 or not isinstance(frame["stress_internal"], list) or len(frame["stress_internal"]) != 3:
                    raise ValueError("invalid frame shape")
                for v in frame["positions_a"] + frame["velocities_a_fs"] + frame["stress_internal"]:
                    vector(v, 3)
                if any(x <= 0 for x in vector(frame["cell_a"], 3)):
                    raise ValueError("invalid cell")
                number(frame["bond_a"])
                number(frame["pressure_internal"])
            def add(quantity, index, error, limit):
                checks.append({"step": step, "quantity": quantity, "index": index, "error": error, "limit": limit, "passed": error <= limit})
            for axis in range(3):
                add("cell_a", [axis], abs(a["cell_a"][axis] - b["cell_a"][axis]), 1e-12)
                for atom in range(2):
                    delta = a["positions_a"][atom][axis] - b["positions_a"][atom][axis]
                    length = a["cell_a"][axis]
                    delta -= length * round(delta / length)
                    add("position_a", [atom, axis], abs(delta), 1e-10)
                    add("velocity_a_fs", [atom, axis], abs(a["velocities_a_fs"][atom][axis] - b["velocities_a_fs"][atom][axis]), 1e-10)
                for other in range(3):
                    add("stress_internal", [axis, other], abs(a["stress_internal"][axis][other] - b["stress_internal"][axis][other]), 1e-12)
            add("pressure_internal", [], abs(a["pressure_internal"] - b["pressure_internal"]), 1e-12)
            for name, frame in (("wrapped", a), ("translated", b)):
                add("bond_relative_error", [name], abs(frame["bond_a"] - 1.0), 1e-4)
        for key in ("wrapped", "translated"):
            if max(abs(v - 40.0) for v in case[key][1]["cell_a"]) > 1e-12 or max(abs(v - 40.0) for v in case[key][2]["cell_a"]) < 1e-3:
                raise ValueError("expected identity first step and subsequent non-identity scaling")
        cases[mode] = {"checks": checks, "failed": sum(not c["passed"] for c in checks),
                       "max_position_error_a": max(c["error"] for c in checks if c["quantity"] == "position_a"),
                       "max_velocity_error_a_fs": max(c["error"] for c in checks if c["quantity"] == "velocity_a_fs")}
    return {"status": "passed" if all(c["failed"] == 0 for c in cases.values()) else "failed", "cases": cases}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", required=True, type=Path)
    parser.add_argument("--axis", choices=("x", "y", "z"), default="x")
    args = parser.parse_args()
    binary = args.gumol.resolve(strict=True)
    binary_hash = sha(binary)
    sources = [Path(__file__).resolve(), PROTOCOL, GATE / "CELL_SCALE_IMAGE_REPAIR_PROTOCOL.md", ROOT / "examples/phase2_barostat_images.rs", ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-core/Cargo.toml", ROOT / "gumol-sim/Cargo.toml", ROOT / "gumol-input/Cargo.toml"]
    sources += sorted((ROOT / "gumol-core/src").rglob("*.rs")) + sorted((ROOT / "gumol-sim/src").rglob("*.rs")) + sorted((ROOT / "gumol-input/src").rglob("*.rs"))
    pins = {str(p.relative_to(ROOT)): sha(p) for p in sources}
    env = {**os.environ, "RAYON_NUM_THREADS": "1"}
    process = subprocess.run([str(binary), args.axis], cwd=ROOT, env=env, capture_output=True, text=True, timeout=120, errors="replace")
    if process.returncode:
        raise RuntimeError(f"diagnostic command failed: {process.stderr[-3000:]}")
    data = json.loads(process.stdout)
    result = check(data)
    if sha(binary) != binary_hash or any(sha(ROOT / p) != h for p, h in pins.items()):
        raise ValueError("source or binary changed during test")
    report = {"schema_version": 1, "status": result["status"], "purpose": "controlled constrained barostat periodic-image investigation", "inputs_sha256": pins, "binary_sha256": binary_hash,
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "rust_version": subprocess.check_output(["rustc", "--version"], text=True).strip(),
              "environment": {"RAYON_NUM_THREADS": "1"}, "axis": args.axis, "command": ["target/release/examples/phase2_barostat_images", args.axis],
              "result": result, "frames": data, "diagnostics_stderr": process.stderr,
              "limitations": "Synthetic force-free periodic invariance test; not pressure reference, constraint virial, thermostat or production validation."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        sys.exit(1)


if __name__ == "__main__":
    main()
