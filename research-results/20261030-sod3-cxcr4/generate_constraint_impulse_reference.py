#!/usr/bin/env python3
"""Generate the locked small-system independent constraint impulse reference."""
import hashlib
import json
import platform
from pathlib import Path

import numpy

from constraint_step_impulses import step

HERE = Path(__file__).resolve().parent
GATE = HERE / "gates/20261107/phase-02-engine"
FIXTURE = GATE / "constraint-impulse-fixture.json"
PROTOCOL = GATE / "CONSTRAINT_IMPULSE_PROTOCOL.md"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    data = json.loads(FIXTURE.read_text())
    if data["schema_version"] != 1 or data["dt_ps"] != [0.001, 0.002] or set(data["cases"]) != {"dimer", "water"}:
        raise ValueError("unexpected fixture")
    results = {name: [step(case, dt, case["nonconstraint_forces_kj_mol_nm"]) for dt in data["dt_ps"]]
               for name, case in data["cases"].items()}
    sources = [FIXTURE, PROTOCOL, Path(__file__).resolve(), HERE / "constraint_step_impulses.py", HERE / "constraint_virial_prototype.py"]
    print(json.dumps({"schema_version": 1, "input_sha256": {str(p.relative_to(HERE)): sha(p) for p in sources},
                      "python_version": platform.python_version(), "numpy_version": numpy.__version__,
                      "results": results, "scope": "independent dense fixed-cell, force-free step diagnostic"}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
