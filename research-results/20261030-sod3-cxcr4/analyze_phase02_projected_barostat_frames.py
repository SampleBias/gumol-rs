#!/usr/bin/env python3
"""Post-hoc compare independently projected saved reference water frames."""
import hashlib
import json
import math
from pathlib import Path
import platform

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GATE = HERE / "gates/20261107/phase-02-engine"
SOURCE = GATE / "barostat-feedback-candidate-initial.json"
PHASE = GATE / "barostat-output-phase-reference.json"
PROTOCOL = GATE / "BAROSTAT_PROJECTED_FRAME_PROTOCOL.md"
PAIRS = ((0, 1), (0, 2), (1, 2))
TARGET = np.array([1., 1., math.sqrt(2)])
MASS = np.array([16., 1., 1.])


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vectors(x, box):
    r = np.array([x[a] - x[b] for a, b in PAIRS])
    return r - box * np.rint(r / box)


def project(positions, box, previous, old_box):
    x = np.array(positions, dtype=float, copy=True)
    old = vectors(previous, old_box)
    jac_old = np.zeros((3, 3, 3))
    for i, (a, b) in enumerate(PAIRS):
        jac_old[i, a] = old[i]
        jac_old[i, b] = -old[i]
    for iteration in range(100):
        r = vectors(x, box)
        residual = 0.5 * (np.einsum("ci,ci->c", r, r) - TARGET**2)
        if np.max(np.abs(residual)) < 1e-13:
            return x, iteration
        jac = np.zeros_like(jac_old)
        for i, (a, b) in enumerate(PAIRS):
            jac[i, a] = r[i]
            jac[i, b] = -r[i]
        matrix = np.einsum("cai,dai,a->cd", jac, jac_old, 1 / MASS)
        correction = np.linalg.solve(matrix, -residual)
        x += np.einsum("c,cai,a->ai", correction, jac_old, 1 / MASS)
    raise ValueError("independent projection failed to converge")


def array(frame, name, shape):
    values = np.asarray(frame[name], dtype=float)
    if values.shape != shape or not np.isfinite(values).all():
        raise ValueError(f"invalid {name}")
    return values


def main():
    inputs = [SOURCE, PHASE, PROTOCOL, Path(__file__).resolve()]
    pins = {str(p.relative_to(ROOT)): digest(p) for p in inputs}
    result = json.loads(SOURCE.read_text())
    if result["status"] != "failed" or json.loads(PHASE.read_text())["status"] != "passed":
        raise ValueError("unexpected prior evidence status")
    cases = result["result"]["cases"]
    if len(cases) != 2 or [c["dt_fs"] for c in cases] != [1.0, 2.0]:
        raise ValueError("unexpected reference cases")
    reports = []
    for case in cases:
        ref = case["gromacs"]
        gumol = case["gumol"]["frames"]
        if len(ref) != 4 or len(gumol) != 4:
            raise ValueError("expected four frames")
        previous = array(ref[0], "positions_a", (3, 3))
        old_box = array(ref[0], "cell_a", (3,))
        if np.max(np.abs(old_box - 40)) > 1e-9 or np.max(np.abs(np.linalg.norm(vectors(previous, old_box), axis=1) - TARGET)) > 1e-9:
            raise ValueError("unexpected initial reference geometry")
        checks = []
        for step, (gmx_frame, actual_frame) in enumerate(zip(ref, gumol)):
            expected_time = step * case["dt_fs"] / 1000
            if gmx_frame["step"] != step or actual_frame["step"] != step or abs(gmx_frame["time_ps"] - expected_time) > 1e-12 or abs(actual_frame["time_ps"] - expected_time) > 1e-12:
                raise ValueError("unexpected timestep identity")
            box = array(gmx_frame, "cell_a", (3,))
            if np.any(box <= 0):
                raise ValueError("invalid cell")
            pos = array(gmx_frame, "positions_a", (3, 3))
            actual = array(actual_frame, "positions_a", (3, 3))
            projected, iterations = (pos.copy(), 0) if step == 0 else project(pos, box, previous, old_box)
            residual = float(np.max(np.abs(np.linalg.norm(vectors(projected, box), axis=1) - TARGET)))
            if residual > 1e-10:
                raise ValueError("projected geometry does not meet target")
            checks.append({"step": step, "projected_positions_a": projected.tolist(), "projection_iterations": iterations,
                           "constraint_max_error_a": residual, "raw_max_error_a": float(np.max(np.abs(pos - actual))),
                           "projected_max_error_a": float(np.max(np.abs(projected - actual)))})
            previous, old_box = projected, box
        reports.append({"dt_fs": case["dt_fs"], "checks": checks,
                        "max_raw_error_a": max(c["raw_max_error_a"] for c in checks),
                        "max_projected_error_a": max(c["projected_max_error_a"] for c in checks)})
    if any(digest(ROOT / name) != expected for name, expected in pins.items()):
        raise ValueError("input changed during analysis")
    report = {"schema_version": 1, "status": "exploratory", "input_sha256": pins, "numpy_version": np.__version__,
              "python_version": platform.python_version(), "cases": reports, "exploration_limit_a": 1e-5,
              "limitations": "Post-hoc projected derived coordinates from a withdrawn candidate; original comparison remains failed. No validated force or pressure convention."}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
