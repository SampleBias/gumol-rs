"""Decompose the CXCR4 reference 41001 saved-frame forces locally and audit the saved CUDA totals."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import openmm as mm
from openmm import unit

from check_timed_mesh import box_vectors, force_array, state_forces
from finer_cuda_check import FRAME_ARRAYS, GRID, WORKLOAD_SHA
import openmm_cuda_benchmark as benchmark
from recount_finer_forces import compare


HERE = Path(__file__).resolve().parent
PREVIOUS = HERE / "finer-cuda-result.json"
GROUPS = {"bonds": 0, "angles": 1, "torsions": 2, "direct_nonbonded": 3, "reciprocal_pme": 4}
CLASSES = {"HarmonicBondForce": "bonds", "HarmonicAngleForce": "angles",
           "PeriodicTorsionForce": "torsions", "NonbondedForce": "direct_nonbonded"}
SUM_TOL = 1e-8  # Absolute kJ/mol/nm for different accumulation orders of the same CPU calculation.


def summary(array):
    return {"max_abs": float(np.max(np.abs(array))), "rms": float(np.sqrt(np.mean(array**2)))}


def distance_from_signed_offset(gpu, baseline, band):
    distance = np.abs(np.abs(gpu - baseline) - 2**31)
    return {"within_band": int(np.count_nonzero(distance <= band)),
            "median_distance": float(np.median(distance)), "p99_distance": float(np.percentile(distance, 99))}


def run(model, assay, previous_arrays, output):
    previous = json.loads(PREVIOUS.read_bytes())
    ref = previous["local_reference_replay"]
    require = benchmark.require
    require(benchmark.sha(Path(benchmark.__file__)) == WORKLOAD_SHA == previous["device"]["benchmark_sha256"]
            and benchmark.PINS == previous["amber_input_sha256"], "benchmark preparation differs")
    require(mm.version.version == previous["device"]["openmm"], "different reference engine")
    require(benchmark.sha(assay / "frame.npz") == previous["source_frame_npz_sha256"], "different original snapshot")
    with np.load(assay / "frame.npz", allow_pickle=False) as frame:
        positions, box, archived_nonreciprocal = frame["positions"], frame["box"], frame["refined"]
    for name, values in (("positions", positions), ("box", box)):
        require(hashlib.sha256(values.tobytes()).hexdigest() == FRAME_ARRAYS[name], f"different saved {name}")
    same_grid = force_array(previous_arrays / "preflight/reference-double.npy", ref["candidate_sha256"])
    fine = force_array(assay / "refined.npy", ref["reference_sha256"])
    gpu = {r["precision"]: force_array(previous_arrays / r["file"], r["sha256"]) for r in previous["static_forces"]}

    system, _, nb = benchmark.prepare(model)
    inventory = [type(f).__name__ for f in system.getForces()]
    require(sorted(inventory) == sorted(CLASSES), f"unexpected force inventory: {inventory}")
    for force in system.getForces():
        force.setForceGroup(GROUPS[CLASSES[type(force).__name__]])
    require(nb.getNonbondedMethod() == mm.NonbondedForce.PME and nb.getIncludeDirectSpace(), "expected full PME")
    nb.setPMEParameters(4.5 / unit.nanometer, *GRID)
    nb.setReciprocalSpaceForceGroup(GROUPS["reciprocal_pme"])
    system.setDefaultPeriodicBoxVectors(*box_vectors(box))
    context = mm.Context(system, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName("Reference"))
    context.setPositions(positions * unit.nanometer)
    alpha, *grid = nb.getPMEParametersInContext(context)
    require(tuple(grid) == GRID and alpha == 4.5, "effective PME parameters differ")
    groups = {key: state_forces(context, groups={index}) for key, index in GROUPS.items()}
    all_groups = state_forces(context)
    require(all(a.shape == fine.shape and np.isfinite(a).all() for a in [*groups.values(), all_groups]),
            "invalid force group")

    bonded = groups["bonds"] + groups["angles"] + groups["torsions"]
    nonreciprocal = bonded + groups["direct_nonbonded"]
    summed = nonreciprocal + groups["reciprocal_pme"]
    errors = {key: float(np.max(np.abs(a-b))) for key, a, b in (
        ("sum_vs_all_groups", summed, all_groups), ("sum_vs_archived_same_mesh", summed, same_grid),
        ("all_groups_vs_archived_same_mesh", all_groups, same_grid),
        ("bonded_plus_direct_vs_archived_nonreciprocal", nonreciprocal, archived_nonreciprocal))}
    require(max(errors.values()) <= SUM_TOL, f"force reassembly failed: {errors}")
    np.save(output / "reassembled.npy", summed, allow_pickle=False)
    np.savez(output / "groups.npz", **groups)
    comparison = compare(assay / "refined.npy", output / "reassembled.npy")
    for key, row in comparison["comparisons"].items():
        for field in ("failed_components", "failed_atoms", "worst_atom_one_based", "axis"):
            require(row[field] == ref["comparisons"][key][field], "finer-reference comparison differs")

    witnesses = {}
    for r in previous["static_forces"]:
        p = r["precision"]
        worst = r["comparison_against_archived_reference"]["force_component"]
        i, j = worst["worst_atom_one_based"] - 1, "xyz".index(worst["axis"])
        witnesses[p] = {"atom_one_based": i + 1, "axis": "xyz"[j], "bonded": float(bonded[i, j]),
                        **{k: float(a[i, j]) for k, a in groups.items()},
                        "reassembled": float(summed[i, j]), "fine_reference": float(fine[i, j]),
                        "saved_cuda_total": float(gpu[p][i, j])}
    band = ref["limits"]["force_component_absolute_kj_mol_nm"]
    offsets = {key: distance_from_signed_offset(gpu["double"], baseline, band) for key, baseline in (
        ("bonded_plus_direct", nonreciprocal), ("complete_cpu_force", summed), ("zero", 0.0))}
    return {"kind": "cxcr4-saved-frame-reference-force-groups-v1", "construct": previous["construct"],
            "platform": context.getPlatform().getName(), "openmm": mm.version.version, "numpy": np.__version__,
            "atoms": system.getNumParticles(), "components": int(summed.size), "constraints": system.getNumConstraints(),
            "unit": "kJ/mol/nm", "mesh": grid, "alpha_per_nm": alpha, "source_frame_sha256": previous["source_frame_npz_sha256"],
            "amber_input_sha256": benchmark.PINS, "worker_sha256": benchmark.sha(Path(__file__)),
            "previous_receipt_sha256": benchmark.sha(PREVIOUS), "previous_cpu_total_sha256": ref["candidate_sha256"],
            "saved_cuda_totals_sha256": {r["precision"]: r["sha256"] for r in previous["static_forces"]},
            "force_classes": inventory, "group_numbers": GROUPS, "component_statistics": {
                k: summary(a) for k, a in {**groups, "bonded": bonded, "total": summed}.items()},
            "reassembly_absolute_limit": SUM_TOL, "max_absolute_differences": errors,
            "comparison_to_fine_reference": comparison, "groups_npz_sha256": benchmark.sha(output / "groups.npz"),
            "previous_worst_cuda_components": witnesses, "double_cuda_offset_check": {
                "offset_magnitude": 2**31, "absolute_band": band, "residual_baselines": offsets}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("model", "assay", "previous_arrays", "output"):
        parser.add_argument(argument, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("use a new output directory")
    with TemporaryDirectory(dir=args.output.parent) as temp:
        stage = Path(temp) / "breakdown"
        stage.mkdir()
        record = run(args.model, args.assay, args.previous_arrays, stage)
        (stage / "force-breakdown.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        stage.rename(args.output)
    print(args.output / "force-breakdown.json")
