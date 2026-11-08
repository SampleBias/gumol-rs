#!/usr/bin/env python3
"""Record prospective variable-cell constraint and trace development checks."""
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


def main():
    names = ["CELL_SCALE_IMAGE_REPAIR_PROTOCOL.md", "BAROSTAT_IMPULSE_TRACE_PROTOCOL.md",
             "cell-scale-settle-fixture.json", "cell-scale-settle-reference.json"]
    inputs = [Path(__file__).resolve(), HERE / "generate_cell_scale_settle_reference.py",
              ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-core/Cargo.toml",
              ROOT / "gumol-sim/Cargo.toml"] + [GATE / name for name in names]
    inputs += sorted((ROOT / "gumol-core/src").rglob("*.rs"))
    inputs += sorted((ROOT / "gumol-sim/src").rglob("*.rs"))
    inputs += sorted((ROOT / "gumol-sim/data/constraint_impulses").glob("*.json"))
    pins = {str(p.relative_to(ROOT)): sha(p) for p in inputs}
    reference = json.loads((GATE / "cell-scale-settle-reference.json").read_text())
    for path, digest in reference["input_sha256"].items():
        if sha(HERE / path) != digest:
            raise ValueError(f"reference input changed: {path}")
    for name in names[2:]:
        if sha(GATE / name) != sha(ROOT / "gumol-sim/data/constraint_impulses" / name):
            raise ValueError(f"test fixture differs from recorded input: {name}")
    commands = [["cargo", "test", "-p", "gumol-sim", "--lib", case, "--", "--nocapture", "--test-threads=1"]
                for case in ("scaled_settle_projection_matches_independent_old_cell_reference", "barostat_trace")]
    env = {**os.environ, "RAYON_NUM_THREADS": "1"}
    results = []
    for command, count, label in zip(commands, (1, 3), ("scaled SETTLE", "scaled barostat trace")):
        run = subprocess.run(command, cwd=ROOT, env=env, capture_output=True, text=True, timeout=180, errors="replace")
        output = run.stdout + "\n" + run.stderr
        if run.returncode or f"test result: ok. {count} passed; 0 failed; 0 ignored;" not in output:
            raise RuntimeError(f"tests failed: {output[-6000:]}")
        match = re.search(re.escape(label) + r" max errors: ([^\r\n]+)", output)
        binary_match = re.search(r"Running unittests .*\(([^)]+)\)", output)
        if not match or not binary_match:
            raise ValueError("missing measurements or test executable")
        values = {k: float(v) for k, v in (field.split("=", 1) for field in match.group(1).split())}
        if set(values) != {"positions_A", "velocities_A_fs", "virial_kj_mol"}:
            raise ValueError("unexpected measurement fields")
        if any(not math.isfinite(v) or v < 0 for v in values.values()):
            raise ValueError("invalid measurement")
        if values["positions_A"] > 1e-8 or values["velocities_A_fs"] > 1e-8 or values["virial_kj_mol"] > 0.002:
            raise ValueError("prospective tolerance exceeded")
        results.append({"command": command, "passed": count, "max_errors": values,
                        "test_executable_sha256": sha((ROOT / binary_match.group(1)).resolve(strict=True))})
    if any(sha(ROOT / path) != digest for path, digest in pins.items()):
        raise ValueError("source or reference changed during tests")
    report = {"schema_version": 1, "status": "passed", "scope": "prescribed variable-cell projection and diagnostic trace",
              "checks": results, "input_sha256": pins, "execution_environment": {"RAYON_NUM_THREADS": "1"},
              "expected_failure_injection": "one test catches an intentional invalid-step panic to check invalidation",
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "rust_version": subprocess.check_output(["rustc", "--version"], text=True).strip(),
              "limitations": "Synthetic prescribed scaling; no validation of physical pressure feedback, thermostat, membranes or study systems."}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
