"""Compare the native molecular pressure tensor at a pinned CXCR4 reference state."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess

import numpy as np
from openmm import app, unit, version

from check_cxcr4_trials import GRID, GATES, inputs, phase2, require
from phase2_membrane_pressure import CONVERSION, reference_pressure
from phase2_pressure_dispersion_audit import lj_energies, mixture_force_tail


PROTOCOL = GATES / "20261109/phase-02-build/recovery-membrane-pressure-protocol-v1.json"
LEVELS = ("dense", "dense-check")
REFINED_LEVELS = ("dense-check", "pressure-refined")
PRESSURE_GRIDS = {**GRID, "pressure-refined": [800, 840, 1050]}


def neighbors(whole, centers, box, strains):
    from scipy.spatial import cKDTree
    # In a strained cell the displacement for any image is (I+strain)*d minus
    # strain times the difference of the two intramolecular offsets.
    strain = max(abs(s) for s in strains)
    require(0 < strain < 1, "invalid finite-difference strain")
    span = float(np.max(np.ptp(whole - centers, axis=0)))
    radius = (1 + strain * span) / (1 - strain) + 1e-11
    require(radius < np.min(box)/2 and strain*(max(box)/2 + span) < min(box)/2 - 1 - 1e-8,
            "cutoff images cannot be certified")
    wrapped = np.mod(whole, box)
    wrapped[wrapped >= box] = 0
    tree = cKDTree(wrapped, boxsize=box)
    for start in range(0, len(whole), 128):
        rows = tree.query_ball_point(wrapped[start:start+128], radius, return_sorted=True)
        for i, row in enumerate(rows, start):
            others = np.asarray(row, dtype=int)
            yield i, others[others > i]


def system_for(model):
    return app.AmberPrmtopFile(str(model / "system.prmtop")).createSystem(
        nonbondedMethod=app.PME, nonbondedCutoff=unit.nanometer * 1, constraints=None,
        rigidWater=False, removeCMMotion=False)


def capture_native(model, out, worker, heating, audit):
    point = inputs(model)
    require(bool(heating) == bool(audit), "supply both heating frame and audited result")
    stage = "conditioned"
    args = [worker, model / "system.prmtop", model / "system.inpcrd", f"--expect-atoms={point['atoms']}"]
    if heating:
        result = phase2.load_json(audit.read_text())
        require(result["bounded_heating_passed"] is True and result["construct"] == point["label"]
                and result["output_sha256"]["state-2000.json"] == phase2.sha(heating)
                and result["capture"]["atoms"] == point["atoms"], "heated frame failed its input checks")
        args.extend([heating, "--state-step=2000"])
        stage = "heated"
    out.mkdir()
    pins = {"construct": point["label"], "stage": stage, "topology_sha256": point["topology_sha256"],
            "coordinates_sha256": point["coordinate_sha256"], "worker_sha256": phase2.sha(worker),
            "protocol_sha256": phase2.sha(PROTOCOL), "worker_args": [str(a) for a in args[1:]]}
    if heating:
        pins.update(frame_sha256=phase2.sha(heating), heating_audit_sha256=phase2.sha(audit))
    for name, switches in (("on", []), ("off", ["--no-dispersion"])):
        pin = out / f"{name}.json"
        with pin.open("xb") as stdout, (out / f"{name}.log").open("xb") as stderr:
            subprocess.run([*args, *switches], stdout=stdout, stderr=stderr,
                           env={**os.environ, "RAYON_NUM_THREADS": "4"}, timeout=1200, check=True)
        pins[name + "_sha256"] = phase2.sha(pin)
    phase2.write_json(out / "inputs.json", pins)


def read_state(model, out, toggle):
    point = inputs(model)
    pins = phase2.load_json((out / "inputs.json").read_text())
    capture = out / f"{toggle}.json"
    require(pins["topology_sha256"] == point["topology_sha256"] and pins["coordinates_sha256"] == point["coordinate_sha256"]
            and pins["protocol_sha256"] == phase2.sha(PROTOCOL) and pins[toggle + "_sha256"] == phase2.sha(capture),
            "pressure input digest differs")
    state = phase2.load_json(capture.read_text())
    require(state["dispersion_correction"] is (toggle == "on") and state["atoms"] == point["atoms"]
            and state["constraints"] == 235151 and state["molecules"] == 64426, "pressure snapshot differs")
    for field in ("positions_nm", "velocities_nm_ps", "forces_kj_mol_nm", "box_nm"):
        state[field] = np.asarray(state[field], dtype=float)
    return state, pins


def reference(model, out, level):
    current, _ = read_state(model, out, "on")
    protocol = phase2.load_json(PROTOCOL.read_text())
    result, force = reference_pressure(system_for(model), current, PRESSURE_GRIDS[level], protocol, neighbors)
    with (out / f"{level}.npz").open("xb") as f:
        np.savez_compressed(f, forces=force)
    result.update(force_sha256=phase2.sha(out / f"{level}.npz"), capture_sha256=phase2.sha(out / "on.json"))
    phase2.write_json(out / f"{level}.json", result)


def compare(model, out, levels=LEVELS):
    on, pins = read_state(model, out, "on")
    off, _ = read_state(model, out, "off")
    protocol = phase2.load_json(PROTOCOL.read_text())
    limits = protocol["limits"]
    pressure = np.asarray(on["pressure_bar"])
    delta = pressure - np.asarray(off["pressure_bar"])
    require(pressure.shape == delta.shape == (3,) and np.isfinite(delta).all(), "invalid tensor diagonal")
    for field, limit in (("positions_nm", 1e-8), ("velocities_nm_ps", 1e-8), ("box_nm", 1e-10), ("forces_kj_mol_nm", 1e-4)):
        require(np.max(np.abs(on[field]-off[field])) <= limit, "dispersion toggle changed the state")
    energy, types = lj_energies(system_for(model), on)
    volume = float(np.prod(on["box_nm"]))
    energy_tail = (energy["true"] - energy["false"]) / volume * CONVERSION
    force_tail = mixture_force_tail(types, volume)
    refs, forces = [], []
    for level in levels:
        r = phase2.load_json((out / f"{level}.json").read_text())
        path = out / f"{level}.npz"
        require(r["grid"] == PRESSURE_GRIDS[level] and r["capture_sha256"] == pins["on_sha256"]
                and r["force_sha256"] == phase2.sha(path) and [a["axis"] for a in r["axes"]] == [0, 1, 2]
                and all([e["strain"] for e in a["estimates"]] == protocol["strains"] for a in r["axes"]),
                "incomplete or mismatched reference")
        with np.load(path) as data:
            f = data["forces"]
        require(f.shape == (on["atoms"], 3) and np.isfinite(f).all(), "invalid reference forces")
        refs.append(r)
        forces.append(f)
    coarse, fine = forces
    native_failures = int(np.sum(abs(on["forces_kj_mol_nm"] - fine) >
                              limits["force_component_absolute_kj_mol_nm"] + limits["force_component_relative"] * abs(fine)))
    mesh_failures = int(np.sum(abs(coarse - fine) > limits["reference_force_convergence_absolute_kj_mol_nm"]
                             + limits["reference_force_convergence_relative"] * abs(fine)))
    axes = []
    for axis in range(3):
        p0, p1 = [np.asarray([e["pressure_bar"] for e in ref["axes"][axis]["estimates"]]) for ref in refs]
        expected = float(p1[-1] + force_tail - energy_tail)
        limit = limits["pressure_absolute_bar"] + limits["pressure_relative"] * abs(expected)
        convergence = limits["strain_and_mesh_convergence_absolute_bar"] + limits["strain_and_mesh_convergence_relative"] * abs(expected)
        mesh = float(max(abs(p1-p0)))
        strain = float(abs(p1[1]-p1[0]))
        error = float(abs(pressure[axis] - expected))
        require(all(math.isfinite(x) for x in (expected, mesh, strain, error)), "nonfinite pressure comparison")
        axes.append({"axis": axis, "native_bar": float(pressure[axis]), "reference_energy_tail_bar": float(p1[-1]),
                     "reference_force_tail_bar": expected, "error_bar": error, "limit_bar": limit,
                     "strain_error_bar": strain, "mesh_error_bar": mesh, "convergence_limit_bar": convergence,
                     "passed": error <= limit and strain <= convergence and mesh <= convergence})
    geometry = max(on["initial_geometry_error"], on["post_step_geometry_error"])
    tail_ok = bool(np.max(abs(delta-force_tail)) < .1)
    return {"state": pins, "openmm": version.version, "platform": "Reference", "native_pressure_bar": pressure.tolist(),
            "reference_meshes": [r["grid"] for r in refs], "axes": axes, "geometry_relative_error": geometry,
            "analytic_force_tail_bar": force_tail, "reference_energy_tail_pressure_bar": energy_tail,
            "native_dispersion_toggle_bar": delta.tolist(), "analytic_tail_passed": tail_ok,
            "native_force_failures": native_failures, "reference_force_failures": mesh_failures,
            "passed_saved_state_pressure": 0 <= geometry <= limits["geometry_relative"] and tail_ok and
                                           native_failures == mesh_failures == 0 and all(a["passed"] for a in axes),
            "qualified_scientific_pilots": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("stage", choices=("capture", *LEVELS, "pressure-refined", "compare", "compare-refined"))
    parser.add_argument("--worker", type=Path)
    parser.add_argument("--heating", type=Path)
    parser.add_argument("--audit", type=Path)
    args = parser.parse_args()
    if args.stage == "capture":
        if args.worker is None:
            parser.error("capture requires --worker")
        capture_native(args.model, args.output, args.worker, args.heating, args.audit)
    elif args.stage in PRESSURE_GRIDS:
        reference(args.model, args.output, args.stage)
    else:
        result = compare(args.model, args.output, REFINED_LEVELS if args.stage == "compare-refined" else LEVELS)
        print(json.dumps(result, indent=2, allow_nan=False))
        raise SystemExit(0 if result["passed_saved_state_pressure"] else 1)
