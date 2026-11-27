"""Isolate the reciprocal-space error of the timed mesh on the pre-heating reference snapshot."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import openmm as mm
from openmm import unit

from openmm_cuda_benchmark import MESH, PINS, prepare, sha

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "20261126/phase-07-qualification"
sys.path.insert(0, str(HERE.parents[4] / "scripts"))
sys.path.insert(0, str(PRIOR))
from refine_conditioned_forces import box_vectors, configure_reference_pme, force_array, read, require, state_forces


GRIDS = {"timed": MESH, "candidate": (512, 540, 672)}


def compare(work, grid, model=None):
    proof_path = PRIOR / "cxcr4-conditioned-force-refinement.json"
    proof = read(proof_path)
    stage = proof["stages"]["refined"]
    require(sha(work / "inputs.json") == stage["inputs_sha256"] and stage["openmm"] == mm.version.version,
            "reference inputs or engine differ")
    inputs = read(work / "inputs.json")
    require(sha(work / "frame.npz") == inputs["frame_sha256"] and inputs["topology_sha256"] == PINS["system.prmtop"],
            "different starting snapshot")
    ref = force_array(work / "refined.npy", stage["force_sha256"])
    amber_delta = None
    with np.load(work / "frame.npz", allow_pickle=False) as frame:
        if model is None:
            system = mm.System()
            nb = mm.NonbondedForce()
            system.addForce(nb)
            for mass, charge in zip(frame["masses"], frame["charges"], strict=True):
                system.addParticle(mass)
                nb.addParticle(charge, 1., 0.)
            configure_reference_pme(system, grid)
            nb.setIncludeDirectSpace(False)
        else:
            system, coordinates, nb = prepare(model)
            source = coordinates.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            baseline = PRIOR / "cxcr4-saved-state-pressure.json"
            require(sha(baseline) == inputs["baseline_sha256"] and read(baseline)["cases"]["conditioned"]["state"]
                    ["coordinates_sha256"] == PINS["system.inpcrd"], "saved snapshot has a different Amber origin")
            amber_delta = float(np.abs(source - frame["positions"]).max())
            nb.setPMEParameters(4.5 / unit.nanometer, *grid)
        system.setDefaultPeriodicBoxVectors(*box_vectors(frame["box"]))
        ctx = mm.Context(system, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName("Reference"))
        ctx.setPositions(frame["positions"] * unit.nanometer)
        force = state_forces(ctx)
        if model is None:
            force = frame["refined"] + force
    alpha, *mesh = nb.getPMEParametersInContext(ctx)
    require(mesh == list(grid) and alpha == stage["alpha_per_nm"] and force.shape == ref.shape
            and np.isfinite(force).all(), "invalid force result")
    absolute = np.abs(force - ref)
    results = {}
    for key in ("force_component", "reference_force_convergence"):
        limits = proof["force_limits"]
        tol = limits[key + "_absolute_kj_mol_nm"] + limits[key + "_relative"] * np.abs(ref)
        i, j = np.unravel_index(np.argmax(absolute / tol), ref.shape)
        results[key] = {"failed_components": int(np.count_nonzero(absolute > tol)),
                        "failed_atoms": int(np.count_nonzero((absolute > tol).any(axis=1))),
                        "worst_atom_one_based": int(i + 1), "axis": "xyz"[j], "error_kj_mol_nm": float(absolute[i, j]),
                        "tolerance_kj_mol_nm": float(tol[i, j]), "worst_ratio": float(absolute[i, j] / tol[i, j])}
    scope = ("same fixed coordinates and direct forces; isolate reciprocal mesh choice before CUDA precision"
             if model is None else "full benchmark Hamiltonian at the exact saved force-reference coordinates")
    return {"kind": "timed-mesh-double-reference-comparison-v1", "mesh": mesh, "reference_mesh": stage["grid"],
            "alpha_per_nm": alpha, "components": int(ref.size), "platform": "Reference", "openmm": mm.version.version,
            "scope": scope, "amber_to_saved_max_coordinate_difference_nm": amber_delta,
            "reference_sha256": stage["force_sha256"], "frame_sha256": inputs["frame_sha256"],
            "prior_receipt_sha256": sha(proof_path), "limits": proof["force_limits"], "comparisons": results}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("--mesh", choices=GRIDS, default="timed")
    p.add_argument("--model", type=Path, help="check the complete benchmark force using the pinned Amber package")
    args = p.parse_args()
    print(json.dumps(compare(args.work, GRIDS[args.mesh], args.model), indent=2, allow_nan=False))
