#!/usr/bin/env python3
"""Run and record the prospective fixed-cell constraint impulse checks."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GATE = HERE / "gates/20261107/phase-02-engine"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def measurements(output, prefix):
    matches = re.findall(r"(?<!force-driven )" + re.escape(prefix) + r" ([^\r\n]+)", output)
    if len(matches) != 1:
        raise ValueError(f"missing or duplicate measurements for {prefix}")
    values = {}
    for field in matches[0].split():
        key, value = field.split("=", 1)
        values[key] = float(value)
        if not math.isfinite(values[key]) or values[key] < 0:
            raise ValueError("invalid comparison measurement")
    return values


def main():
    inputs = [Path(__file__).resolve(), ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-core/Cargo.toml", ROOT / "gumol-sim/Cargo.toml",
              GATE / "CONSTRAINT_IMPULSE_PROTOCOL.md", GATE / "CONSTRAINT_IMPULSE_FORCE_PROTOCOL.md", GATE / "CONSTRAINT_IMPULSE_SETTLE_PROTOCOL.md",
              HERE / "generate_constraint_impulse_reference.py", HERE / "generate_constraint_impulse_force_reference.py", HERE / "generate_constraint_impulse_settle_reference.py",
              HERE / "constraint_step_impulses.py", HERE / "constraint_virial_prototype.py", HERE / "validate_settle_lj_reference.py",
              HERE / "gates/20261105/dispersion/settle-lj-reference.json", ROOT / "tests/constraint-pressure-reference.rs"]
    inputs += sorted((ROOT / "gumol-core/src").rglob("*.rs")) + sorted((ROOT / "gumol-sim/src").rglob("*.rs"))
    inputs += sorted((ROOT / "gumol-sim/data/constraint_impulses").glob("*.json"))
    inputs += [GATE / name for name in ("constraint-impulse-fixture.json", "constraint-impulse-reference.json",
                                        "constraint-impulse-force-fixture.json", "constraint-impulse-force-reference.json", "constraint-impulse-settle-reference.json")]
    pins = {str(p.relative_to(ROOT)): sha(p) for p in inputs}
    env = {**os.environ, "RAYON_NUM_THREADS": "1"}
    command = ["cargo", "test", "-p", "gumol-sim", "--lib", "constraint_impulse", "--", "--nocapture", "--test-threads=1"]
    result = subprocess.run(command, cwd=ROOT, env=env, capture_output=True, text=True, timeout=180, errors="replace")
    output = result.stdout + "\n" + result.stderr
    if result.returncode or not re.search(r"test result: ok\. 7 passed; 0 failed; 0 ignored;", output):
        raise RuntimeError(f"constraint impulse tests failed:\n{output[-6000:]}")
    settle_command = ["cargo", "test", "-p", "gumol", "--test", "constraint-pressure-reference", "forced_settle_impulses_match_independent_dense_reference", "--", "--nocapture", "--test-threads=1"]
    settle_result = subprocess.run(settle_command, cwd=ROOT, env=env, capture_output=True, text=True, timeout=180, errors="replace")
    settle_output = settle_result.stdout + "\n" + settle_result.stderr
    if settle_result.returncode or not re.search(r"test result: ok\. 1 passed; 0 failed; 0 ignored;", settle_output):
        raise RuntimeError(f"force-driven SETTLE impulse test failed:\n{settle_output[-6000:]}")
    if any(sha(ROOT / path) != digest for path, digest in pins.items()):
        raise ValueError("reference or source changed during the tests")
    standard = measurements(output, "constraint impulse max errors:")
    forced = measurements(output, "force-driven constraint impulse max errors:")
    settle = measurements(settle_output, "SETTLE impulse max errors:")
    if (standard["positions_A"] >= 1e-8 or standard["velocities_A_fs"] >= 1e-8 or
        max(standard["position_virial_kj_mol"], standard["velocity_virial_kj_mol"], standard["total_virial_kj_mol"]) >= 0.002 or
        forced["positions_A"] >= 1e-8 or forced["velocities_A_fs"] >= 1e-8 or
        forced["forces_kj_mol_nm"] >= 1e-6 or forced["virial_kj_mol"] >= 0.002 or
        settle["positions_A"] >= 1e-5 or settle["velocities_A_fs"] >= 1e-6 or
        settle["forces_kj_mol_nm"] >= 1e-5 or settle["virial_kj_mol"] >= 0.003):
        raise ValueError("measured error exceeds predeclared bound")
    executable = re.search(r"Running unittests .*\(([^)]+)\)", output)
    if not executable:
        raise ValueError("test executable path missing")
    binary = (ROOT / executable.group(1)).resolve(strict=True)
    settle_binary = re.search(r"Running tests/constraint-pressure-reference\.rs \(([^)]+)\)", settle_output)
    if not settle_binary:
        raise ValueError("SETTLE test executable path missing")
    report = {"schema_version": 1, "status": "passed", "scope": "opt-in fixed-cell constraint-impulse development diagnostic",
              "standard_max_errors": standard, "force_driven_max_errors": forced, "settle_max_errors": settle,
              "focused_tests": 8, "ignored": 0, "expected_failure_injection": "a deliberately invalid step panics and is caught to verify invalidation",
              "commands": [command, settle_command], "execution_environment": {"RAYON_NUM_THREADS": "1"},
              "test_executable_sha256": sha(binary), "settle_test_executable_sha256": sha((ROOT / settle_binary.group(1)).resolve(strict=True)), "input_sha256": pins,
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "rust_version": subprocess.check_output(["rustc", "--version"], text=True).strip(),
              "cargo_version": subprocess.check_output(["cargo", "--version"], text=True).strip(),
              "limitations": "Synthetic fixed-cell diagnostics, not pressure coupling, thermostat, production models, independent validation of the finished application or study readiness."}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
