"""Assess the returned CXCR4 reference heating artifacts at the Phase 2 limits."""
import argparse
import json
from pathlib import Path

import numpy as np
from openmm import app, unit

from check_cxcr4_trials import inputs, phase2, require
import phase2_geometry as geometry


def audit(model, output):
    point = inputs(model)
    capture = phase2.load_json((output / "capture.json").read_text())
    require(capture["atoms"] == point["atoms"] and capture["completed_steps"] == 2000,
            "incomplete native capture")
    counts = capture["device"]
    require(counts == {"pair": [2001, 0, 0], "coulomb": [2001, 0, 0]}, "strict device counters differ")
    require(capture["hardware"]["coulomb_neighbors_feature"] is True, "worker feature differs")
    history = phase2.verify_history(output / "constraints.jsonl", 2000)
    require(history["constraint_count"] == capture["constraints"] == 235151, "constraint count differs")
    rows = [phase2.load_json(line) for line in (output / "samples.jsonl").read_text().splitlines()]
    require([r["step"] for r in rows] == list(range(10, 2001, 10)), "samples missing or reordered")
    for row in rows:
        require(row["time_ps"] == row["step"] / 1000 and 0 < row["temperature_k"] < 1000
                and np.isfinite([row["potential_kj_mol"], row["kinetic_kj_mol"]]).all()
                and row["volume_nm3"] == rows[0]["volume_nm3"] > 0, "invalid native sample")
    topology = app.AmberPrmtopFile(str(model / "system.prmtop"))
    system = topology.createSystem(removeCMMotion=False)
    masses = [system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles())]
    bonds = [(a.index, b.index) for a, b in topology.topology.bonds()]
    contacts = []
    for step in (1000, 2000):
        frame = phase2.load_json((output / f"state-{step}.json").read_text())
        q, v, box = [np.asarray(frame[name]) for name in ("positions_nm", "velocities_nm_ps", "box_nm")]
        sample = rows[step // 10 - 1]
        require(frame["step"] == step and frame["temperature_k"] == sample["temperature_k"]
                and q.shape == v.shape == (point["atoms"], 3) and box.shape == (3,)
                and np.isfinite(v).all() and np.isclose(np.prod(box), sample["volume_nm3"], rtol=1e-12),
                "frame or cell differs from sample")
        _, owners = geometry.whole_molecules(q, box, bonds)
        contacts.append({"step": step, **geometry.heavy_contact_lower_bound(q, box, owners, masses)})
    temperature_passed = abs(capture["late_mean_temperature_k"] - 303.15) <= 5
    require(capture["temperature_screen_passed"] is temperature_passed, "temperature decision differs")
    return {"bounded_heating_passed": temperature_passed and all(c["distance_nm"] >= .2 for c in contacts),
            "construct": point["label"], "capture": capture, "sample_count": len(rows), "geometry": history,
            "temperature_range_k_sampled": [min(r["temperature_k"] for r in rows), max(r["temperature_k"] for r in rows)],
            "contacts": contacts, "timing": phase2.load_json((output / "timing.json").read_text()),
            "output_sha256": {p.name: phase2.sha(p) for p in sorted(output.iterdir()) if p.is_file()}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = audit(args.model, args.output)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if result["bounded_heating_passed"] else 1)
