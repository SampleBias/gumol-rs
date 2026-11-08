#!/usr/bin/env python3
"""Compare scaled force-driven constraint traces with dense NumPy steps."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GATE = HERE / "gates/20261107/phase-02-engine"
SOURCE = HERE / "gates/20261105/dispersion/settle-lj-reference.json"
PROTOCOL = GATE / "SCALED_FORCE_IMPULSE_PROTOCOL.md"
PAIRS = ((0, 1), (0, 2), (1, 2))
TARGET = np.array([0.09572, 0.09572, 0.1513900655])
BAR_PER_KJ_MOL_NM3 = 1e25 / 6.02214076e23


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def jacobian(positions, box):
    r = np.array([positions[i] - positions[j] for i, j in PAIRS])
    r -= box * np.rint(r / box)
    j = np.zeros((3, 4, 3))
    for c, (a, b) in enumerate(PAIRS):
        j[c, a], j[c, b] = r[c], -r[c]
    return r, j


def force(positions, box):
    r = positions[0] - positions[3]
    r -= box * np.rint(r / box)
    r2 = float(np.dot(r, r))
    if not np.isfinite(r2) or not 0 < r2 < 0.8**2:
        raise ValueError("fixture outside selected LJ cutoff")
    s6 = (0.3**2 / r2) ** 3
    pair = 24 * 0.4 * (2 * s6**2 - s6) * r / r2
    f = np.zeros((4, 3))
    f[0], f[3] = pair, -pair
    return f, np.outer(r, pair)


def position_projection(old, old_box, trial, box, mass):
    r0, j0 = jacobian(old, old_box)
    x = trial.copy()
    lambdas = np.zeros(3)
    for _ in range(100):
        r, j = jacobian(x, box)
        residual = 0.5 * (np.einsum("ci,ci->c", r, r) - TARGET**2)
        if np.max(np.abs(residual)) < 1e-15:
            return x, lambdas, r0
        matrix = np.einsum("cai,dai,a->cd", j, j0, 1 / mass)
        change = np.linalg.solve(matrix, -residual)
        lambdas += change
        x += np.einsum("c,cai,a->ai", change, j0, 1 / mass)
    raise ValueError("position projection did not converge")


def velocity_projection(x, box, velocity, mass):
    r, j = jacobian(x, box)
    matrix = np.einsum("cai,dai,a->cd", j, j, 1 / mass)
    lambdas = np.linalg.solve(matrix, -np.einsum("cai,ai->c", j, velocity))
    return velocity + np.einsum("c,cai,a->ai", lambdas, j, 1 / mass), lambdas, r


def reference(data, dt):
    x = np.asarray(data["positions_nm"], dtype=float)
    v = np.asarray(data["velocities_nm_ps"], dtype=float)
    box = np.asarray(data["box_nm"], dtype=float)
    mass = np.asarray(data["masses_u"], dtype=float)
    if x.shape != (4, 3) or v.shape != (4, 3) or box.shape != (3,) or mass.shape != (4,) or any(not np.isfinite(a).all() for a in (x, v, box, mass)) or np.any(box <= 0) or np.any(mass <= 0) or data["constraints"] != [[0, 1], [0, 2], [1, 2]]:
        raise ValueError("invalid source fixture")
    x, _, _ = position_projection(x, box, x, box, mass)
    v, _, _ = velocity_projection(x, box, v, mass)
    f, _ = force(x, box)
    applied = np.ones(3)
    frames = [{"positions_nm": x.tolist(), "velocities_nm_ps": v.tolist(), "forces_kj_mol_nm": f.tolist(), "box_nm": box.tolist(), "trace": None}]
    for _ in range(3):
        old, old_box = x.copy(), box.copy()
        half = v + 0.5 * dt * f / mass[:, None]
        trial = old * applied + half * dt
        box = old_box * applied
        x, lp, old_r = position_projection(old, old_box, trial, box, mass)
        half += (x - trial) / dt
        f_next, physical_virial = force(x, box)
        kinetic = np.einsum("i,ij,ik->jk", mass, half, half)
        feedback = (kinetic + physical_virial) / np.prod(box) * BAR_PER_KJ_MOL_NM3
        lateral = 0.5 * (feedback[0, 0] + feedback[1, 1])
        scale = 1 - (0.005 / (3 * (1.25 / dt))) * np.array([150 - lateral, 150 - lateral, 150 - feedback[2, 2]])
        unprojected = half + 0.5 * dt * f_next / mass[:, None]
        v, lv, new_r = velocity_projection(x, box, unprojected, mass)
        pvir = np.einsum("c,ci,cj->ij", lp / dt**2, old_r, old_r)
        vvir = np.einsum("c,ci,cj->ij", lv / dt, new_r, new_r)
        rcheck, jcheck = jacobian(x, box)
        if np.max(np.abs(np.linalg.norm(rcheck, axis=1) - TARGET)) > 1e-10 or np.max(np.abs(np.einsum("cai,ai->c", jcheck, v))) > 1e-10:
            raise ValueError("reference constraints not satisfied")
        frames.append({"positions_nm": x.tolist(), "velocities_nm_ps": v.tolist(), "forces_kj_mol_nm": f_next.tolist(),
                       "box_nm": box.tolist(), "trace": {"applied_scale": np.diag(applied).tolist(), "next_scale": np.diag(scale).tolist(),
                       "feedback_bar": feedback.tolist(), "feedback_velocities_nm_ps": half.tolist(),
                       "position_virial_kj_mol": pvir.tolist(), "velocity_virial_kj_mol": vvir.tolist()}})
        applied, f = scale, f_next
    return frames


def compare(actual, expected, dt):
    if not isinstance(actual, dict) or set(actual) != {"schema_version", "dt_fs", "frames"} or actual["schema_version"] != 1 or actual["dt_fs"] != dt * 1000 or not isinstance(actual["frames"], list) or len(actual["frames"]) != 4:
        raise ValueError("invalid Gumol result identity")
    checks = []
    def add(step, name, value, target, shape, limit):
        a, b = np.asarray(value, dtype=float), np.asarray(target, dtype=float)
        if a.shape != shape or b.shape != shape or not np.isfinite(a).all() or not np.isfinite(b).all():
            raise ValueError(f"invalid {name}")
        for index in np.ndindex(shape):
            error = float(abs(a[index] - b[index]))
            checks.append({"step": step, "quantity": name, "index": list(index), "actual": float(a[index]), "expected": float(b[index]), "error": error, "limit": limit, "passed": error <= limit})
    for i, (a, b) in enumerate(zip(actual["frames"], expected)):
        if not isinstance(a, dict) or set(a) != {"step", "positions_nm", "velocities_nm_ps", "forces_kj_mol_nm", "box_nm", "trace"} or a["step"] != i:
            raise ValueError("invalid frame")
        for name, shape, limit in (("positions_nm", (4, 3), 1e-8), ("velocities_nm_ps", (4, 3), 1e-5),
                                   ("forces_kj_mol_nm", (4, 3), 1e-5), ("box_nm", (3,), 1e-8)):
            add(i, name, a[name], b[name], shape, limit)
        if i == 0:
            if a["trace"] is not None:
                raise ValueError("unexpected initial trace")
            continue
        t, u = a["trace"], b["trace"]
        if not isinstance(t, dict) or set(t) != set(u):
            raise ValueError("invalid trace")
        for name, shape, limit in (("applied_scale", (3, 3), 1e-10), ("next_scale", (3, 3), 1e-10),
                                   ("feedback_bar", (3, 3), .001), ("feedback_velocities_nm_ps", (4, 3), 1e-5),
                                   ("position_virial_kj_mol", (3, 3), .002), ("velocity_virial_kj_mol", (3, 3), .002)):
            add(i, name, t[name], u[name], shape, limit)
    nonzero_scale = max(abs(np.asarray(expected[2]["trace"]["applied_scale"]).diagonal() - 1))
    nonzero_force = float(np.max(np.abs(np.asarray(expected[0]["forces_kj_mol_nm"]))))
    nonzero_velocity = float(np.max(np.abs(np.asarray(expected[0]["velocities_nm_ps"]))))
    if nonzero_scale <= 1e-6 or nonzero_force <= 1e-5 or nonzero_velocity <= 1e-5:
        raise ValueError("fixture is insensitive to scaling, force or motion")
    return {"status": "passed" if all(c["passed"] for c in checks) else "failed", "checks": checks,
            "sensitivity": {"scale_difference": float(nonzero_scale), "zero_force_difference_kj_mol_nm": nonzero_force, "velocity_nm_ps": nonzero_velocity}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    args = parser.parse_args()
    binary = args.gumol.resolve(strict=True)
    binary_hash = sha(binary)
    inputs = [Path(__file__).resolve(), SOURCE, PROTOCOL, ROOT / "examples/phase2_scaled_force_impulses.rs", ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-core/Cargo.toml", ROOT / "gumol-sim/Cargo.toml"]
    inputs += sorted((ROOT / "gumol-core/src").rglob("*.rs")) + sorted((ROOT / "gumol-sim/src").rglob("*.rs"))
    pins = {str(p.relative_to(ROOT)): sha(p) for p in inputs}
    data = json.loads(SOURCE.read_text())["input"]
    env = {**os.environ, "RAYON_NUM_THREADS": "1"}
    cases = []
    for dt in (.001, .002):
        expected = reference(data, dt)
        command = [str(binary), str(SOURCE), str(dt * 1000)]
        proc = subprocess.run(command, cwd=ROOT, env=env, text=True, capture_output=True, timeout=120, errors="replace")
        if proc.returncode:
            raise RuntimeError(f"Gumol failed: {proc.stderr[-3000:]}")
        actual = json.loads(proc.stdout)
        cases.append({"dt_fs": dt * 1000, "command": command, "actual": actual, "expected": expected,
                      "comparison": compare(actual, expected, dt)})
    if sha(binary) != binary_hash or any(sha(ROOT / path) != h for path, h in pins.items()):
        raise ValueError("inputs changed during comparison")
    report = {"schema_version": 1, "status": "passed" if all(c["comparison"]["status"] == "passed" for c in cases) else "failed",
              "input_sha256": pins, "gumol_binary_sha256": binary_hash, "python_version": platform.python_version(), "numpy_version": np.__version__,
              "environment": {"RAYON_NUM_THREADS": "1"}, "cases": cases,
              "limitations": "Reused force-driven fixture; tests actual uncorrected legacy feedback and diagnostic impulses, not a validated variable-cell pressure convention or study readiness."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
