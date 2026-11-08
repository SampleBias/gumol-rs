#!/usr/bin/env python3
"""Generate a dense impulse regression from the existing SETTLE/LJ state."""
import hashlib
import json
import platform
from pathlib import Path

import numpy as np

from constraint_step_impulses import step
from validate_settle_lj_reference import lj_terms

HERE = Path(__file__).resolve().parent
GATE = HERE / "gates/20261107/phase-02-engine"
SOURCE = HERE / "gates/20261105/dispersion/settle-lj-reference.json"
PROTOCOL = GATE / "CONSTRAINT_IMPULSE_SETTLE_PROTOCOL.md"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    state = source["input"]
    initial = lj_terms(np.asarray(state["positions_nm"]))[1]
    if not np.allclose(initial, state["nonconstraint_forces_kj_mol_nm"], atol=1e-10, rtol=0):
        raise ValueError("source and analytic initial forces differ")
    state["nonconstraint_forces_kj_mol_nm"] = initial.tolist()
    results = []
    for dt in (0.001, 0.002):
        temporary = step(state, dt, np.zeros_like(initial))
        final = lj_terms(np.asarray(temporary["positions_nm"]))[1]
        result = step(state, dt, final)
        result["initial_forces_kj_mol_nm"] = initial.tolist()
        result["final_forces_kj_mol_nm"] = final.tolist()
        results.append(result)
    sources = [SOURCE, PROTOCOL, Path(__file__).resolve(), HERE / "constraint_step_impulses.py", HERE / "constraint_virial_prototype.py", HERE / "validate_settle_lj_reference.py"]
    print(json.dumps({"schema_version": 1, "dt_ps": [0.001, 0.002],
                      "input_sha256": {str(p.relative_to(HERE)): sha(p) for p in sources},
                      "python_version": platform.python_version(), "numpy_version": np.__version__,
                      "results": results, "scope": "independent dense impulse regression on previously studied SETTLE/LJ state"}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
