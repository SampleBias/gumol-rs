"""Check mesh sensitivity of the first failed CXCR4 pressure-trial force."""
import argparse
import json
from pathlib import Path
import resource
import time

import numpy as np
import openmm as mm
from openmm import app, unit

from check_cxcr4_trials import HERE, inputs, phase2, require

MESHES = {"larger": [384, 400, 525], "largest": [448, 480, 600],
          "dense": [672, 720, 900], "dense-check": [768, 810, 1024]}


def probe(work, name):
    started = time.monotonic()
    point = inputs(work)
    origin = json.loads((HERE / "cxcr4-native.json").read_bytes())
    path = work / "native/capture.json"
    require(phase2.sha(path) == origin["capture_sha256"], "native capture differs")
    frame = json.loads(path.read_bytes())["trials"][0]
    require(frame["step"] == 1 and len(frame["positions_nm"]) == point["atoms"], "first frame differs")
    native = np.asarray(frame["forces_kj_mol_nm"])
    prm = app.AmberPrmtopFile(str(work / "system.prmtop"))
    system = prm.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * unit.nanometer,
                              constraints=None, rigidWater=False, removeCMMotion=False)
    nb, = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    nb.setUseDispersionCorrection(True)
    nb.setUseSwitchingFunction(False)
    nb.setExceptionsUsePeriodicBoundaryConditions(True)
    nb.setPMEParameters(4.5 / unit.nanometer, *MESHES[name])
    box = np.diag(frame["box_nm"]) * unit.nanometer
    system.setDefaultPeriodicBoxVectors(*box)
    ctx = mm.Context(system, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(np.asarray(frame["positions_nm"]) * unit.nanometer)
    force = ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
    require(force.shape == native.shape and np.isfinite(force).all(), "invalid reference force")
    with np.load(work / "fine/force-1.npz") as archive:
        fine = archive["forces"]
    comparisons = {}
    refs = {"native": native, "fine": fine}
    previous_mesh = {"largest": "larger", "dense": "largest", "dense-check": "dense"}.get(name)
    if previous_mesh:
        with np.load(work / (previous_mesh + "-force.npz")) as archive:
            refs[previous_mesh] = archive["forces"]
    for label, previous in refs.items():
        scale = 1 if label == "native" else .1
        delta = np.abs(previous - force)
        failures = delta > scale * (.01 + 1e-4 * np.abs(force))
        comparisons[label] = {"components_outside_limit": int(np.sum(failures)),
                              "max_difference_kJ_mol_nm": float(delta.max())}
    with (work / (name + "-force.npz")).open("xb") as out:
        np.savez_compressed(out, forces=force)
    return {"mesh": MESHES[name], "step": 1, "openmm": mm.version.version, "platform": "Reference",
            "alpha_per_nm": 4.5, "native_capture_sha256": origin["capture_sha256"], "comparisons": comparisons,
            "wall_seconds": time.monotonic() - started, "peak_rss_KiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("mesh", choices=MESHES)
    args = parser.parse_args()
    print(json.dumps(probe(args.work, args.mesh), allow_nan=False, indent=2))
