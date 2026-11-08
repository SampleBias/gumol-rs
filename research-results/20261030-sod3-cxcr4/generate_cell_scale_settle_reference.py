#!/usr/bin/env python3
"""Generate a dense independent reference for prescribed SETTLE scaling."""
import hashlib
import json
import platform
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
GATE = HERE / "gates/20261107/phase-02-engine"
FIXTURE = GATE / "cell-scale-settle-fixture.json"
PROTOCOL = GATE / "CELL_SCALE_IMAGE_REPAIR_PROTOCOL.md"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def calculate(data, translated, legacy):
    x0 = np.asarray(data["positions_nm"], dtype=float).copy()
    if translated:
        x0[1, 0] += data["box_nm"][0]
    box0 = np.asarray(data["box_nm"], dtype=float)
    scale = np.asarray(data["scale"], dtype=float)
    box1 = box0 * scale
    mass = np.asarray(data["masses_u"], dtype=float)
    pairs = data["constraints"]
    target = np.asarray(data["target_nm"], dtype=float)
    dt = data["dt_ps"]

    def jacobian(positions, box):
        r = np.array([positions[i] - positions[j] for i, j in pairs])
        r -= box * np.rint(r / box)
        jac = np.zeros((len(pairs), len(mass), 3))
        for index, (i, j) in enumerate(pairs):
            jac[index, i] = r[index]
            jac[index, j] = -r[index]
        return r, jac

    r0, j0 = jacobian(x0, box1 if legacy else box0)
    free = x0 * scale
    x1 = free.copy()
    lam_pos = np.zeros(len(pairs))
    for iteration in range(100):
        r1, j1 = jacobian(x1, box1)
        residual = 0.5 * (np.einsum("ci,ci->c", r1, r1) - target**2)
        if np.max(np.abs(residual)) < 1e-14:
            break
        matrix = np.einsum("cai,dai,a->cd", j1, j0, 1 / mass)
        increment = np.linalg.solve(matrix, -residual)
        lam_pos += increment
        x1 += np.einsum("c,cai,a->ai", increment, j0, 1 / mass)
    else:
        raise ValueError("independent position projection did not converge")
    half = (x1 - free) / dt
    r1, j1 = jacobian(x1, box1)
    matrix = np.einsum("cai,dai,a->cd", j1, j1, 1 / mass)
    lam_vel = np.linalg.solve(matrix, -np.einsum("cai,ai->c", j1, half))
    v1 = half + np.einsum("c,cai,a->ai", lam_vel, j1, 1 / mass)
    position_virial = np.einsum("c,ci,cj->ij", lam_pos / dt**2, r0, r0)
    velocity_virial = np.einsum("c,ci,cj->ij", lam_vel / dt, r1, r1)
    return {"positions_nm": x1.tolist(), "velocities_nm_ps": v1.tolist(),
            "position_projection_virial_kj_mol": position_virial.tolist(),
            "velocity_projection_virial_kj_mol": velocity_virial.tolist(),
            "candidate_step_average_virial_kj_mol": (position_virial + velocity_virial).tolist(),
            "position_iterations": iteration, "max_squared_distance_residual_nm2": float(np.max(np.abs(2 * residual)))}


def main():
    data = json.loads(FIXTURE.read_text())
    if data["schema_version"] != 1 or data["scale"] != [0.9998, 1.0001, 1.00005] or data["dt_ps"] != 0.001:
        raise ValueError("invalid fixture identity")
    reference = {str(translated).lower(): calculate(data, translated, False) for translated in (False, True)}
    legacy = {str(translated).lower(): calculate(data, translated, True) for translated in (False, True)}
    # The negative control must show that the fixture detects the wrong cell.
    discrepancies = {name: float(np.max(np.abs(np.asarray(reference[name]["positions_nm"]) - np.asarray(legacy[name]["positions_nm"]))) * 10) for name in reference}
    if not any(value > 1e-8 for value in discrepancies.values()):
        raise ValueError("legacy-cell negative control is insensitive")
    sources = [FIXTURE, PROTOCOL, Path(__file__).resolve()]
    print(json.dumps({"schema_version": 1, "input_sha256": {str(p.relative_to(HERE)): sha(p) for p in sources},
                      "python_version": platform.python_version(), "numpy_version": np.__version__,
                      "reference": reference, "legacy_negative_control": legacy,
                      "legacy_position_errors_a": discrepancies,
                      "scope": "independent prescribed-cell three-site projection; no pressure coupling"}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
