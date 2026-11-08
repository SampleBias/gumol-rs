#!/usr/bin/env python3
"""Post-hoc exploration of position impulses in the failed timing fixture."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
GATE = HERE / "gates/20261107/phase-02-engine"
SOURCE = GATE / "barostat-time-sync-reference.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    if source["status"] != "failed" or len(source["result"]["cases"]) != 4:
        raise ValueError("unexpected matched-time observation")
    rows = []
    for case in source["result"]["cases"]:
        gumol, reference = case["gumol"]["frames"][2], case["gromacs"][1]
        impulse = gumol["trace"]["constraint_impulse"]
        volume = 1.0
        for length in gumol["cell_a"]:
            volume *= length / 10.0
        pos = sum(impulse["position_virial_kj_mol"][i][i] for i in range(3))
        velocity = sum(impulse["velocity_virial_kj_mol"][i][i] for i in range(3))
        factor = 16.60539067173847 / (3.0 * volume)
        rows.append({"dt_fs": case["dt_fs"], "mode": case["mode"],
                     "gumol_time_ps": gumol["time_ps"], "gromacs_time_ps": reference["time_ps"],
                     "gromacs_pressure_bar": reference["pressure_bar"],
                     "gumol_completed_pressure_bar": gumol["pressure_bar"],
                     "position_only_twice_plus_gumol_pressure_bar": gumol["pressure_bar"] + 2.0 * pos * factor,
                     "step_average_plus_gumol_pressure_bar": gumol["pressure_bar"] + (pos + velocity) * factor,
                     "max_cell_length_difference_a": max(abs(a - b) for a, b in zip(gumol["cell_a"], reference["cell_a"]))})
    print(json.dumps({"schema_version": 1, "scope": "post-hoc unmatched-time exploration, not a validation",
                      "source_sha256": sha(SOURCE), "script_sha256": sha(Path(__file__).resolve()),
                      "rows": rows,
                      "limitations": "Pairs the first nonidentity scales at different timestamps, uses one force-free dimer and does not establish a general pressure or barostat convention."}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
