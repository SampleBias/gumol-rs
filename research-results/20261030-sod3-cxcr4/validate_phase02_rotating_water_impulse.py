#!/usr/bin/env python3
"""Compare Gumol's fixed-cell impulse pressure on a reused moving water."""
import argparse
import json
import os
from pathlib import Path
import subprocess

import numpy as np

import validate_phase02_bonded_forces as bonded
from validate_phase02_rigid_water_pressure import BAR_PER_KJ_MOL_NM3

ROOT, GATE = bonded.ROOT, bonded.GATE
PROTOCOL = GATE / "ROTATING_WATER_IMPULSE_PROTOCOL.md"
PHASE = GATE / "barostat-output-phase-reference.json"
PRESSURE = GATE / "barostat-rigid-pressure-reference.json"


def values(data, name, shape):
    result = np.asarray(data[name], dtype=float)
    if result.shape != shape or not np.isfinite(result).all():
        raise ValueError(f"invalid {name}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    args = parser.parse_args()
    binary = args.gumol.resolve(strict=True)
    binary_hash = bonded.sha(binary)
    inputs = [Path(__file__).resolve(), Path(bonded.__file__).resolve(),
              ROOT / "research-results/20261030-sod3-cxcr4/validate_phase02_rigid_water_pressure.py",
              ROOT / "examples/phase2_rotating_water_pressure.rs", PROTOCOL, PHASE, PRESSURE,
              ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-core/Cargo.toml", ROOT / "gumol-sim/Cargo.toml"]
    inputs += sorted((ROOT / "gumol-core/src").rglob("*.rs")) + sorted((ROOT / "gumol-sim/src").rglob("*.rs"))
    pins = {str(path.relative_to(ROOT)): bonded.sha(path) for path in inputs}
    phase, pressure = json.loads(PHASE.read_text()), json.loads(PRESSURE.read_text())
    if phase["status"] != "passed" or pressure["status"] != "passed":
        raise ValueError("required prior reference failed")
    env = {**os.environ, "RAYON_NUM_THREADS": "1"}
    cases = []
    for dt in (1., 2.):
        pc = next(c for c in phase["result"]["cases"] if c["dt_fs"] == dt)
        rc = next(c for c in pressure["result"]["cases"] if c["dt_fs"] == dt)
        command = [str(binary), str(dt)]
        run = subprocess.run(command, cwd=ROOT, env=env, text=True, capture_output=True, timeout=120, errors="replace")
        if run.returncode:
            raise RuntimeError(f"Gumol failed: {run.stderr[-3000:]}")
        data = json.loads(run.stdout)
        if set(data) != {"schema_version", "dt_fs", "positions_a", "velocities_a_fs", "uncorrected_stress_bar", "constraint_virial_kj_mol", "volume_nm3"} or data["schema_version"] != 1 or data["dt_fs"] != dt or abs(data["volume_nm3"] - 64) > 1e-10:
            raise ValueError("unexpected Gumol result identity")
        pos, vel = values(data, "positions_a", (3, 3)), values(data, "velocities_a_fs", (3, 3))
        stress = values(data, "uncorrected_stress_bar", (3, 3))
        virial = values(data, "constraint_virial_kj_mol", (3, 3))
        ref = pc["pressure_off"]
        reference_pos = np.asarray(ref["position"][1][1:]).reshape(3, 3) * 10
        reference_vel = np.asarray(ref["velocity"][1][1:]).reshape(3, 3) * 0.01
        reference_pressure = values(rc, "reference_pressure_bar", (3, 3))
        independent_pressure = values(rc["independent"], "pressure_bar", (3, 3))
        corrected = stress + virial / data["volume_nm3"] * BAR_PER_KJ_MOL_NM3
        position_error = float(np.max(np.abs(pos - reference_pos)))
        velocity_error = float(np.max(np.abs(vel - reference_vel)))
        reference_error = float(np.max(np.abs(corrected - reference_pressure)))
        independent_error = float(np.max(np.abs(corrected - independent_pressure)))
        sensitivity = float(np.max(np.abs(corrected - stress)))
        passed = position_error <= 1e-5 and velocity_error <= 1e-6 and max(reference_error, independent_error) <= 5e-6 and sensitivity > 2e-5
        cases.append({"dt_fs": dt, "passed": bool(passed), "command": command, "gumol": data,
                      "candidate_pressure_bar": corrected.tolist(), "position_error_a": position_error,
                      "velocity_error_a_fs": velocity_error, "gromacs_pressure_max_error_bar": reference_error,
                      "independent_pressure_max_error_bar": independent_error,
                      "negative_control_max_difference_bar": sensitivity})
    if bonded.sha(binary) != binary_hash or any(bonded.sha(ROOT / path) != h for path, h in pins.items()):
        raise ValueError("inputs changed during comparison")
    report = {"schema_version": 1, "status": "passed" if all(c["passed"] for c in cases) else "failed",
              "input_sha256": pins, "gumol_binary_sha256": binary_hash, "numpy_version": np.__version__,
              "execution_environment": {"RAYON_NUM_THREADS": "1"}, "cases": cases,
              "limitations": "Reused force-free rotating water; fixed-cell diagnostic, not variable-cell feedback or production validation."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
