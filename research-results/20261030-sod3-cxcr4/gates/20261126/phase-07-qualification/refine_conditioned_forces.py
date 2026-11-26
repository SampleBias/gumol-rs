"""Reproduce and refine the saved CXCR4 reference 41001 pre-heating force comparison."""
import argparse
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
import openmm as mm
from openmm import unit

from check_pressure_frame import PROTOCOL, phase2, read_state, require, system_for
from phase2_membrane_pressure import configure_reference_pme


HERE = Path(__file__).resolve().parent
BASELINE = HERE / "cxcr4-saved-state-pressure.json"
PLAN = HERE / "CXCR4_TRIAL_PROTOCOL.md"
GRIDS = {"control": (768, 810, 1024), "refined": (800, 840, 1050), "translated": (800, 840, 1050)}
GIB = 1024**3
RESERVE = 384 * 1024**2
ADDRESS_CAP = 15 * GIB
PINNED_SHAPE = (266965, 3)


def read(path):
    return phase2.load_json(path.read_text())


def force_array(path, pin):
    require(phase2.sha(path) == pin, f"force digest mismatch: {path.name}")
    if path.suffix == ".npz":
        with np.load(path, allow_pickle=False) as data:
            values = data["forces"]
    else:
        values = np.load(path, allow_pickle=False)
    require(values.shape == PINNED_SHAPE and np.isfinite(values).all(), "invalid force array")
    return values


def compare_components(first, second, limits, prefix):
    require(first.shape == second.shape and first.ndim == 2 and first.shape[1] == 3
            and np.isfinite(first).all() and np.isfinite(second).all(), "invalid force pair")
    error = np.abs(first - second)
    bound = limits[prefix + "_absolute_kj_mol_nm"] + limits[prefix + "_relative"] * np.abs(second)
    failures = [{"atom_index_zero_based": int(i), "axis": "xyz"[j], "coarse": float(first[i, j]),
                 "fine": float(second[i, j]), "absolute_difference": float(error[i, j]), "limit": float(bound[i, j])}
                for i, j in np.argwhere(error > bound)]
    worst = np.unravel_index(np.argmax(error / bound), first.shape)
    return {"components": int(first.size), "failures": failures, "max_ratio_to_limit": float((error / bound)[worst]),
            "worst_atom_index_zero_based": int(worst[0]), "worst_axis": "xyz"[worst[1]],
            "worst_difference": float(error[worst]), "worst_limit": float(bound[worst])}


def baseline(model, saved):
    case = read(BASELINE)["cases"]["conditioned"]
    require(case["openmm"] == mm.version.version and case["platform"] == "Reference", "different reference engine")
    state, pins = read_state(model, saved, "on")
    require(all(pins.get(k) == v for k, v in case["state"].items()), "different saved configuration")
    arrays = []
    for grid, level in zip(case["reference_meshes"], ("dense", "dense-check"), strict=True):
        ref = saved / (level + ".json")
        digests = case["reference_outputs"][level]
        require(phase2.sha(ref) == digests["reference_sha256"], "different saved reference")
        meta = read(ref)
        require(meta["capture_sha256"] == pins["on_sha256"] and meta["grid"] == grid
                and meta["force_sha256"] == digests["force_sha256"], "different reference input")
        arrays.append(force_array(saved / (level + ".npz"), digests["force_sha256"]))
    limits = read(PROTOCOL)["limits"]
    orig = compare_components(*arrays, limits, "reference_force_convergence")
    native = compare_components(state["forces_kj_mol_nm"], arrays[-1], limits, "force_component")
    require(orig["failures"] == case["reference_force_comparison"]["failures"]
            and len(orig["failures"]) == case["reference_force_failures"] == 20
            and len(native["failures"]) == case["native_force_failures"] == 0, "baseline did not reproduce")
    return state, arrays[-1], orig


def grid_shift(box, stage):
    return box / (2 * np.asarray(GRIDS[stage])) if stage == "translated" else np.zeros(3)


def box_vectors(box):
    return [mm.Vec3(*v) * unit.nanometer for v in np.diag(box)]


def state_forces(ctx, **kwargs):
    return ctx.getState(getForces=True, **kwargs).getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)


def prepare(model, saved, output):
    state, _, orig = baseline(model, saved)
    output.mkdir()
    system = system_for(model)
    require(all(f.getForceGroup() == 0 for f in system.getForces()), "unexpected Amber force groups")
    # The direct group uses the pinned Ewald alpha. The small mesh is excluded from this evaluation.
    nb = configure_reference_pme(system, (64, 64, 64))
    nb.setReciprocalSpaceForceGroup(1)
    box, q = state["box_nm"], state["positions_nm"]
    vectors = box_vectors(box)
    system.setDefaultPeriodicBoxVectors(*vectors)
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPeriodicBoxVectors(*vectors)
    direct = {}
    for stage in ("refined", "translated"):
        ctx.setPositions((q + grid_shift(box, stage)) * unit.nanometer)
        direct[stage] = state_forces(ctx, groups={0})
    charges = [nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(len(q))]
    masses = [system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(len(q))]
    np.savez(output / "frame.npz", positions=q, box=box, charges=charges, masses=masses, **direct)
    phase2.write_json(output / "inputs.json", {"baseline_sha256": phase2.sha(BASELINE),
                      "plan_sha256": phase2.sha(PLAN), "topology_sha256": phase2.sha(model / "system.prmtop"),
                      "frame_sha256": phase2.sha(output / "frame.npz"), "original_failures": orig["failures"]})


def worker(model, output, stage):
    resource.setrlimit(resource.RLIMIT_AS, (ADDRESS_CAP, ADDRESS_CAP))
    inputs = read(output / "inputs.json")
    require(inputs["baseline_sha256"] == phase2.sha(BASELINE) and inputs["plan_sha256"] == phase2.sha(PLAN)
            and phase2.sha(model / "system.prmtop") == inputs["topology_sha256"]
            and phase2.sha(output / "frame.npz") == inputs["frame_sha256"], "prepared input changed")
    with np.load(output / "frame.npz", allow_pickle=False) as frame:
        q, box, charges, masses = [frame[k] for k in ("positions", "box", "charges", "masses")]
        direct = frame["translated" if stage == "translated" else "refined"]
    require(q.shape == direct.shape == PINNED_SHAPE and box.shape == (3,) and np.all(box > 0)
            and charges.shape == masses.shape == (len(q),) and np.all(masses > 0)
            and all(np.isfinite(a).all() for a in (q, box, charges, masses, direct)), "invalid prepared system")
    grid = GRIDS[stage]
    system = mm.System()
    nb = mm.NonbondedForce()
    system.addForce(nb)
    for mass, charge in zip(masses, charges, strict=True):
        system.addParticle(mass)
        nb.addParticle(charge, 1., 0.)
    configure_reference_pme(system, grid)
    nb.setIncludeDirectSpace(False)
    vectors = box_vectors(box)
    system.setDefaultPeriodicBoxVectors(*vectors)
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPeriodicBoxVectors(*vectors)
    shift = grid_shift(box, stage)
    ctx.setPositions((q + shift) * unit.nanometer)
    values = direct + state_forces(ctx)
    alpha, *actual_grid = nb.getPMEParametersInContext(ctx)
    require(tuple(actual_grid) == grid and abs(alpha - 4.5) < 1e-12
            and values.shape == PINNED_SHAPE and np.isfinite(values).all(), "invalid measured parameters or forces")
    path = output / (stage + ".npy")
    with path.open("xb") as stream:
        np.save(stream, values, allow_pickle=False)
    phase2.write_json(output / (stage + "-worker.json"), {"grid": list(grid), "shift_nm": shift.tolist(),
                      "alpha_per_nm": 4.5, "force_sha256": phase2.sha(path), "openmm": mm.version.version,
                      "platform": ctx.getPlatform().getName(), "inputs_sha256": phase2.sha(output / "inputs.json"),
                      "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024})


def available_bytes():
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            return int(line.split()[1]) * 1024
    raise ValueError("Linux MemAvailable is required")


def measure(model, saved, output, stage):
    require(not (output / (stage + "-run.json")).exists() and not (output / (stage + ".npy")).exists(),
            "stage already recorded")
    start = time.monotonic()
    expected = math.prod(GRIDS["control"]) * 16 + GIB
    if stage != "control":
        control = read(output / "control-run.json")
        require(control["status"] == "passed" and control["control_max_abs_difference"] <= 1e-7,
                "archived control did not reproduce")
        expected = read(output / "control-worker.json")["peak_rss_bytes"] + 16 * (
            math.prod(GRIDS[stage]) - math.prod(GRIDS["control"]))
    info = {"stage": stage, "projected_peak_bytes": expected, "reserve_bytes": RESERVE,
            "address_cap_bytes": ADDRESS_CAP, "timeout_seconds": 1200, "available_before_bytes": available_bytes()}
    info["minimum_available_bytes"] = info["available_before_bytes"]
    info["status"] = "blocked"
    try:
        info["available_on_request_bytes"] = info["available_before_bytes"]
        while info["available_before_bytes"] < expected + RESERVE and time.monotonic() - start < 120:
            time.sleep(1)
            info["available_before_bytes"] = available_bytes()
        require(info["available_before_bytes"] >= expected + RESERVE, "insufficient physical memory headroom")
        info["minimum_available_bytes"] = info["available_before_bytes"]
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", OPENMM_CPU_THREADS="1", MALLOC_ARENA_MAX="2")
        with subprocess.Popen([sys.executable, "-B", __file__, "worker", str(model), str(output), stage], env=env) as proc:
            try:
                while proc.poll() is None:
                    available = available_bytes()
                    info["minimum_available_bytes"] = min(available, info["minimum_available_bytes"])
                    require(available >= RESERVE, "physical memory reserve reached")
                    require(time.monotonic() - start < 1200, "reference worker timed out")
                    time.sleep(0.25)
            finally:
                if proc.poll() is None:
                    proc.kill()
            require(proc.returncode == 0, f"reference worker exited {proc.returncode}")
        if stage == "control":
            case = read(BASELINE)["cases"]["conditioned"]
            fine = force_array(saved / "dense-check.npz", case["reference_outputs"]["dense-check"]["force_sha256"])
            actual = force_array(output / "control.npy", read(output / "control-worker.json")["force_sha256"])
            info["control_max_abs_difference"] = float(np.max(np.abs(actual - fine)))
            require(info["control_max_abs_difference"] <= 1e-7, "force-only control differs from archived forces")
        info["status"] = "passed"
    except (ValueError, OSError) as error:
        info["reason"] = str(error)
        raise
    finally:
        info["elapsed_seconds"] = time.monotonic() - start
        phase2.write_json(output / (stage + "-run.json"), info)


def compare(model, saved, output):
    state, fine, orig = baseline(model, saved)
    limits = read(PROTOCOL)["limits"]
    inputs = read(output / "inputs.json")
    require(inputs["baseline_sha256"] == phase2.sha(BASELINE) and inputs["plan_sha256"] == phase2.sha(PLAN),
            "comparison inputs changed")
    require(inputs["original_failures"] == orig["failures"] and phase2.sha(output / "frame.npz") == inputs["frame_sha256"]
            and phase2.sha(model / "system.prmtop") == inputs["topology_sha256"], "prepared artifacts changed")
    with np.load(output / "frame.npz", allow_pickle=False) as frame:
        require(np.array_equal(frame["positions"], state["positions_nm"]) and np.array_equal(frame["box"], state["box_nm"]),
                "prepared frame differs from the pinned capture")
    measured, stages = {}, {}
    for stage, grid in GRIDS.items():
        run, result = [read(output / (stage + suffix + ".json")) for suffix in ("-run", "-worker")]
        shift = grid_shift(state["box_nm"], stage)
        require(run["status"] == "passed" and run["stage"] == stage and result["grid"] == list(grid)
                and np.array_equal(result["shift_nm"], shift) and result["alpha_per_nm"] == 4.5
                and result["openmm"] == mm.version.version and result["platform"] == "Reference"
                and result["inputs_sha256"] == phase2.sha(output / "inputs.json"), "stage receipt differs")
        projected = (math.prod(GRIDS["control"]) * 16 + GIB if stage == "control" else
                     stages["control"]["peak_rss_bytes"] + 16 * (math.prod(grid) - math.prod(GRIDS["control"])))
        require(run["projected_peak_bytes"] == projected and run["reserve_bytes"] == RESERVE
                and run["address_cap_bytes"] == ADDRESS_CAP and run["timeout_seconds"] == 1200
                and run["available_before_bytes"] >= projected + RESERVE and run["minimum_available_bytes"] >= RESERVE
                and 0 < result["peak_rss_bytes"] <= ADDRESS_CAP, "recorded memory guard differs")
        measured[stage] = force_array(output / (stage + ".npy"), result["force_sha256"])
        stages[stage] = {**result, **run}
    diff = float(np.max(np.abs(measured["control"] - fine)))
    require(diff == stages["control"]["control_max_abs_difference"] and diff <= 1e-7, "control evidence differs")
    checks = {}
    for stage in ("refined", "translated"):
        checks["fine_to_" + stage] = compare_components(fine, measured[stage], limits, "reference_force_convergence")
        checks["native_to_" + stage] = compare_components(state["forces_kj_mol_nm"], measured[stage], limits, "force_component")
    checks["refined_to_translated"] = compare_components(measured["refined"], measured["translated"],
                                                         limits, "reference_force_convergence")
    original_components = {(f["atom_index_zero_based"], f["axis"]) for f in orig["failures"]}
    for check in checks.values():
        outside = {(f["atom_index_zero_based"], f["axis"]) for f in check["failures"]}
        check["original_discrepancies_within_limit"] = len(original_components - outside)
    return {"kind": "cxcr4-conditioned-force-refinement-v1", "construct": "CXCR4_reference-41001",
            "baseline_sha256": phase2.sha(BASELINE), "plan_sha256": phase2.sha(PLAN), "limits_sha256": phase2.sha(PROTOCOL),
            "units": "kJ/mol/nm", "original_reference_failures": len(orig["failures"]),
            "original_reference_max_ratio": orig["max_ratio_to_limit"],
            "force_limits": {k: v for k, v in limits.items() if "force" in k}, "stages": stages,
            "comparisons": checks, "passed_force_refinement": all(not c["failures"] for c in checks.values())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    for op in ("prepare", "compare", "measure", "worker"):
        cmd = sub.add_parser(op)
        cmd.add_argument("model", type=Path)
        if op != "worker":
            cmd.add_argument("saved", type=Path)
        cmd.add_argument("output", type=Path)
        if op in ("measure", "worker"):
            cmd.add_argument("stage", choices=GRIDS)
    args = parser.parse_args()
    if args.operation == "prepare":
        prepare(args.model, args.saved, args.output)
    elif args.operation == "worker":
        worker(args.model, args.output, args.stage)
    elif args.operation == "measure":
        measure(args.model, args.saved, args.output, args.stage)
    else:
        result = compare(args.model, args.saved, args.output)
        print(json.dumps(result, indent=2, allow_nan=False))
        raise SystemExit(0 if result["passed_force_refinement"] else 1)
