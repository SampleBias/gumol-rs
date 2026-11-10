#!/usr/bin/env python3
"""Assess the bounded 1 ps GPU pilot, preserving incomplete results."""
import hashlib
import json
import math
from pathlib import Path
import sys

import phase2


def main():
    out = Path(sys.argv[1])
    code = int(sys.argv[2])
    report = {"schema_version": 1, "status": "failed", "worker_exit_code": code,
              "scope": "Fixed-cell 1 ps NVT engineering pilot; no equilibration or pressure acceptance."}
    try:
        if code:
            raise ValueError("worker did not complete; retain partial diagnostics")
        capture = phase2.load_json((out / "capture.json").read_text())
        if capture["completed_steps"] != 1000 or capture["atoms"] != 32512 or capture["constraints"] != 25856:
            raise ValueError("unexpected completed step, atom, or constraint count")
        for channel in ("pair", "coulomb"):
            success, fallback, error = capture["device"][channel]
            if success <= 0 or fallback or error:
                raise ValueError(f"required GPU {channel} counters failed")
        report["geometry"] = phase2.verify_history(out / "constraints.jsonl", 1000)
        samples = [phase2.load_json(line) for line in (out / "samples.jsonl").read_text().splitlines()]
        if len(samples) != 100 or any(row["step"] != (i + 1) * 10 for i, row in enumerate(samples)):
            raise ValueError("samples missing or out of order")
        for row in samples:
            for key in ("temperature_k", "potential_kj_mol", "kinetic_kj_mol",
                        "volume_nm3", "step_seconds", "elapsed_seconds"):
                if not math.isfinite(float(row[key])):
                    raise ValueError(f"non-finite {key}")
        for step in (250, 500, 750, 1000):
            state = phase2.load_json((out / f"state-{step}.json").read_text())
            if state["kind"] != "geometry-frame-not-restart" or state["step"] != step:
                raise ValueError("invalid geometry frame")
            for field in ("positions_nm", "velocities_nm_ps"):
                data = state[field]
                if len(data) != 32512 or any(len(v) != 3 or not all(math.isfinite(float(x)) for x in v) for v in data):
                    raise ValueError(f"invalid {field}")
        report["capture"] = capture
        report["sample_count"] = len(samples)
        report["temperature_k"] = {"first": samples[0]["temperature_k"],
                                   "last": samples[-1]["temperature_k"],
                                   "min": min(row["temperature_k"] for row in samples),
                                   "max": max(row["temperature_k"] for row in samples)}
        report["status"] = "completed_bounded_pilot"
    except Exception as error:
        report["failure"] = str(error)
    report["output_sha256"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in out.iterdir() if p.is_file()}
    phase2.write_json(out / "manifest.json", report)
    print(json.dumps(report, allow_nan=False))
    return int(report["status"] != "completed_bounded_pilot")


if __name__ == "__main__":
    raise SystemExit(main())
