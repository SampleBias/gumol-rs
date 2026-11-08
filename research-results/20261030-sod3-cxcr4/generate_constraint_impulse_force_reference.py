#!/usr/bin/env python3
"""Generate the predeclared force-driven dense constraint impulse reference."""
import hashlib
import json
import platform
from pathlib import Path

import numpy as np

from constraint_step_impulses import step

HERE = Path(__file__).resolve().parent
GATE = HERE / "gates/20261107/phase-02-engine"
FIXTURE = GATE / "constraint-impulse-force-fixture.json"
PROTOCOL = GATE / "CONSTRAINT_IMPULSE_FORCE_PROTOCOL.md"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def spring_force(positions, k, rest):
    positions = np.asarray(positions, dtype=float)
    vector = positions[0] - positions[2]
    distance = np.linalg.norm(vector)
    if not np.isfinite(distance) or distance <= 0:
        raise ValueError("invalid spring geometry")
    force = -k * (distance - rest) * vector / distance
    return np.array([force, [0.0, 0.0, 0.0], -force])


def main():
    data = json.loads(FIXTURE.read_text())
    if data["schema_version"] != 1 or data["dt_ps"] != [0.001, 0.002]:
        raise ValueError("unexpected fixture")
    initial = spring_force(data["positions_nm"], data["spring_k_kj_mol_nm2"], data["spring_rest_nm"])
    state = {key: data[key] for key in ("positions_nm", "velocities_nm_ps", "masses_u", "constraints", "box_nm")}
    state["nonconstraint_forces_kj_mol_nm"] = initial.tolist()
    results = []
    for dt in data["dt_ps"]:
        temporary = step(state, dt, np.zeros_like(initial))
        final = spring_force(temporary["positions_nm"], data["spring_k_kj_mol_nm2"], data["spring_rest_nm"])
        result = step(state, dt, final)
        result["initial_forces_kj_mol_nm"] = initial.tolist()
        result["final_forces_kj_mol_nm"] = final.tolist()
        results.append(result)
    sources = [FIXTURE, PROTOCOL, Path(__file__).resolve(), HERE / "constraint_step_impulses.py", HERE / "constraint_virial_prototype.py"]
    print(json.dumps({"schema_version": 1, "input_sha256": {str(p.relative_to(HERE)): sha(p) for p in sources},
                      "python_version": platform.python_version(), "numpy_version": np.__version__,
                      "results": results, "scope": "independent dense fixed-cell harmonic-force diagnostic"}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
