"""Assess the returned CXCR4 reference heating artifacts at the Phase 2 limits."""
import argparse
import json
from pathlib import Path
import shutil
import tarfile
import tempfile

import numpy as np
from openmm import app, unit

from check_cxcr4_trials import inputs, phase2, require
from membrane_observables import assess as membrane_observables
from phase2_membrane_heating import check_temperature_window
from study_attempt import snapshot
import phase2_geometry as geometry


def frame_readback(frame, step, sample, masses, initial_box, thermal_denom):
    require(frame["schema_version"] == 1 and frame["kind"] == "geometry-frame-not-restart"
            and frame["step"] == step and frame["temperature_k"] == sample["temperature_k"], "wrong heating frame")
    q, v, box = [np.asarray(frame[name], dtype=float) for name in ("positions_nm", "velocities_nm_ps", "box_nm")]
    require(q.shape == v.shape == (len(masses), 3) and box.shape == (3,)
            and np.isfinite(q).all() and np.isfinite(v).all() and np.all(box > 0)
            and np.allclose(box, initial_box, rtol=1e-12, atol=0)
            and np.isclose(np.prod(box), sample["volume_nm3"], rtol=1e-12, atol=0), "invalid fixed-cell frame")
    kinetic = float(0.5 * np.sum(masses[:, None] * v**2))
    temperature = 2 * kinetic / thermal_denom
    require(np.isclose(kinetic, sample["kinetic_kj_mol"], rtol=1e-6, atol=0)
            and np.isclose(temperature, sample["temperature_k"], rtol=1e-6, atol=0),
            "saved velocities differ from kinetic energy or temperature")
    return q, box, {"step": step, "kinetic_kj_mol": kinetic, "temperature_k": temperature}


def audit(model, output):
    point = inputs(model)
    capture = phase2.load_json((output / "capture.json").read_text())
    require(capture["atoms"] == point["atoms"] and capture["completed_steps"] == 2000,
            "incomplete native capture")
    counts = capture["device"]
    require(counts == {"pair": [2001, 0, 0], "coulomb": [2001, 0, 0]}, "strict device counters differ")
    hardware = capture["hardware"]
    require(hardware["coulomb_neighbors_feature"] is True and hardware["max_atoms"] == point["atoms"]
            and "RTX PRO 6000 Blackwell" in hardware["model"] and hardware["compute_capability"] == 120
            and hardware["memory_MiB"] >= 90000, "worker feature or host differs from the qualified profile")
    history = phase2.verify_history(output / "constraints.jsonl", 2000)
    require(history["constraint_count"] == capture["constraints"] == 235151, "constraint count differs")
    rows = [phase2.load_json(line) for line in (output / "samples.jsonl").read_text().splitlines()]
    window = check_temperature_window(capture, rows)
    timing = phase2.load_json((output / "timing.json").read_text())
    require(type(timing["worker_exit"]) is int and timing["worker_exit"] == 0, "heating worker failed")
    gas_constant = unit.MOLAR_GAS_CONSTANT_R.value_in_unit(unit.kilojoule_per_mole / unit.kelvin)
    thermal_denom = (3 * point["atoms"] - history["constraint_count"]) * gas_constant
    for row in rows:
        require(row["time_ps"] == row["step"] / 1000 and 0 < row["temperature_k"] < 1000
                and np.isfinite(row["potential_kj_mol"])
                and np.isclose(2 * row["kinetic_kj_mol"] / thermal_denom, row["temperature_k"], rtol=1e-6, atol=0)
                and row["volume_nm3"] == rows[0]["volume_nm3"] > 0, "invalid native sample")
    topology = app.AmberPrmtopFile(str(model / "system.prmtop"))
    system = topology.createSystem(removeCMMotion=False)
    masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles())])
    cell = app.AmberInpcrdFile(str(model / "system.inpcrd")).getBoxVectors().value_in_unit(unit.nanometer)
    initial_box = np.diag(cell)
    require(np.array_equal(cell, np.diag(initial_box)), "expected an orthorhombic initial box")
    bonds = [(a.index, b.index) for a, b in topology.topology.bonds()]
    contacts, endpoints = [], []
    for step in (1000, 2000):
        frame = phase2.load_json((output / f"state-{step}.json").read_text())
        q, box, endpoint = frame_readback(frame, step, rows[step // 10 - 1], masses, initial_box, thermal_denom)
        endpoints.append(endpoint)
        _, owners = geometry.whole_molecules(q, box, bonds)
        contacts.append({"step": step, **geometry.heavy_contact_lower_bound(q, box, owners, masses)})
    return {"bounded_heating_passed": capture["temperature_screen_passed"] and all(c["distance_nm"] >= .2 for c in contacts),
            "construct": point["label"], "capture": capture, "sample_count": len(rows), "geometry": history,
            "temperature_window": window, "endpoint_velocity_readback": endpoints,
            "temperature_range_k_sampled": [min(r["temperature_k"] for r in rows), max(r["temperature_k"] for r in rows)],
            "contacts": contacts, "timing": timing,
            "output_sha256": {p.name: phase2.sha(p) for p in sorted(output.iterdir()) if p.is_file()}}


def unpack_return(archive, destination):
    names = {"capture.json", "timing.json", "samples.jsonl", "constraints.jsonl", "state-1000.json", "state-2000.json"}
    remaining = {f"heating/{name}" for name in names}
    byte_count = 0
    with tarfile.open(archive, "r|gz") as package:
        for item in package:
            if item.isdir() and item.name == "heating":
                continue
            require(item.isfile() and item.name in remaining, "unexpected or repeated heating archive member")
            remaining.remove(item.name)
            byte_count += item.size
            require(byte_count <= 600_000_000, "heating archive exceeds the return size limit")
            with package.extractfile(item) as source, (destination / Path(item.name).name).open("xb") as dest:
                shutil.copyfileobj(source, dest)
    require(not remaining, "incomplete heating archive")


def audit_archive(model, archive, pin):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        retained = root / "return.tar.gz"
        snapshot(archive, retained, pin)
        frames = root / "heating"
        frames.mkdir()
        unpack_return(retained, frames)
        result = audit(model, frames)
        result["archive_sha256"] = pin
        result["membrane"] = membrane_observables(model, result["construct"], frames)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--archive-sha256", help="verify and read a returned heating.tar.gz using this external digest")
    args = parser.parse_args()
    if args.archive_sha256 is None:
        result = audit(args.model, args.output)
    else:
        result = audit_archive(args.model, args.output, args.archive_sha256)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if result["bounded_heating_passed"] else 1)
