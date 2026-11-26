"""Compare the prepared CXCR4 reference pressure trials with two OpenMM meshes."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
GATES = HERE.parents[1]
ROOT = GATES.parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import phase2
from phase2_membrane_reference import reference_trials
from study_attempt import require

CONDITIONED = GATES / "20261122/phase-04-cxcr4/membranes/conditioned"
CONSTRAINTS = {"CXCR4_reference-41001": 235151, "CXCR4_E343D-41001": 235149}
GRID = {"coarse": [256, 270, 350], "fine": [288, 300, 400],
        "dense": [672, 720, 900], "dense-check": [768, 810, 1024], "extra": [864, 900, 1152]}
COMPARISONS = {"compare": ("coarse", "fine"), "compare-dense": ("dense", "dense-check"),
               "compare-extra": ("dense-check", "extra")}


def inputs(work, construct="CXCR4_reference-41001"):
    require(construct in CONSTRAINTS, "unknown preparation")
    point = json.loads((CONDITIONED / construct / "fine-point.json").read_bytes())
    require(point["label"] == construct and point["passes_static_comparison"]
            and all(v["passed"] for v in point["projected_force_screens"].values()), "prepared reference failed")
    for name, key in (("system.prmtop", "topology_sha256"), ("system.inpcrd", "coordinate_sha256")):
        require(phase2.sha(work / name) == point[key], "prepared input mismatch")
    return point


def evaluate(work, level, construct):
    from openmm import app, unit, version
    point = inputs(work, construct)
    native = work / "native"
    geometry = phase2.verify_history(native / "constraints.jsonl", 8)
    capture = json.loads((native / "capture.json").read_bytes())
    require(capture["atoms"] == point["atoms"] and capture["completed_steps"] == 8
            and capture["constraints"] == geometry["constraint_count"] == CONSTRAINTS[construct]
            and [r["step"] for r in capture["trials"]] == list(range(1, 9)), "invalid trial capture")
    for trial in capture["trials"]:
        for field in ("positions_nm", "forces_kj_mol_nm"):
            values = np.asarray(trial[field], dtype=float)
            require(values.shape == (point["atoms"], 3) and np.isfinite(values).all(), "invalid captured array")
            trial[field] = values
    prm = app.AmberPrmtopFile(str(work / "system.prmtop"))
    system = prm.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * unit.nanometer,
                              constraints=None, rigidWater=False, removeCMMotion=False)
    out = work / level
    out.mkdir()
    result = reference_trials(system, capture, out, GRID[level])
    result.update(capture_sha256=phase2.sha(native / "capture.json"), openmm=version.version,
                  topology_sha256=point["topology_sha256"], coordinates_sha256=point["coordinate_sha256"],
                  geometry=geometry)
    phase2.write_json(out / "result.json", result)


def compare(work, levels, construct):
    point = inputs(work, construct)
    coarse, fine = [json.loads((work / level / "result.json").read_bytes()) for level in levels]
    capture_pin = phase2.sha(work / "native/capture.json")
    for level, result in zip(levels, (coarse, fine), strict=True):
        require(result["grid"] == GRID[level] and result["capture_sha256"] == capture_pin
                and result["topology_sha256"] == point["topology_sha256"]
                and result["coordinates_sha256"] == point["coordinate_sha256"]
                and [r["step"] for r in result["checks"]] == list(range(1, 9)), "mismatched reference inputs")
    convergence = []
    for a, b in zip(coarse["checks"], fine["checks"], strict=True):
        step = b["step"]
        with np.load(work / levels[0] / f"force-{step}.npz") as first, np.load(work / levels[1] / f"force-{step}.npz") as second:
            fa, fb = first["forces"], second["forces"]
        require(fa.shape == fb.shape == (point["atoms"], 3) and np.isfinite(fa).all() and np.isfinite(fb).all(),
                "invalid reference force arrays")
        delta = np.abs(fa - fb)
        convergence.append({"step": step, "force_failures": int(np.sum(delta > .001 + 1e-5 * np.abs(fb))),
                            "max_force_delta": float(delta.max()), "energy_change_error": abs(a["energy_change"] - b["energy_change"]),
                            "energy_change_limit": .001 + 1e-6 * abs(b["energy_change"])})
    native_ok = all(c["force_failures"] == 0 and c["energy_change_error"] <= c["energy_change_limit"]
                    and c["cost_error"] <= .001 and c["decision_matches"] for c in fine["checks"])
    mesh_ok = all(c["force_failures"] == 0 and c["energy_change_error"] <= c["energy_change_limit"] for c in convergence)
    coverage = 0 < fine["accepted"] < 8 and fine["proposal_axes"] == ["lateral", "normal"]
    return {"construct": point["label"], "native_vs_fine_passed": native_ok, "mesh_convergence_passed": mesh_ok,
            "trial_coverage_passed": coverage, "preheating_trial_checks_passed": native_ok and mesh_ok and coverage,
            "coarse": coarse,
            "fine": fine, "convergence": convergence, "qualified_pilots": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("stage", choices=(*GRID, *COMPARISONS))
    parser.add_argument("--construct", choices=CONSTRAINTS, default="CXCR4_reference-41001")
    args = parser.parse_args()
    if args.stage in COMPARISONS:
        result = compare(args.work, COMPARISONS[args.stage], args.construct)
        print(json.dumps(result, indent=2, allow_nan=False))
        sys.exit(0 if result["preheating_trial_checks_passed"] else 1)
    evaluate(args.work, args.stage, args.construct)
