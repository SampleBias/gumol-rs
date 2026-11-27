"""Compare split force readbacks with the retained same-frame, same-mesh reference arrays."""
import argparse
import json
from pathlib import Path

import numpy as np

from recount_finer_forces import sha


HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def force(path, digest):
    require(sha(path) == digest, f"force digest differs for {path}")
    result = np.load(path, allow_pickle=False)
    require(result.shape == (266965, 3) and np.isfinite(result).all(), "invalid force readback")
    return result


def compare_force(measured, expected, limits):
    difference = np.abs(measured - expected)
    bound = limits["force_component_absolute_kj_mol_nm"] + limits["force_component_relative"] * np.abs(expected)
    outside = difference > bound
    return {"failed_components": int(outside.sum()), "failed_atoms": int(outside.any(axis=1).sum()),
            "max_abs_difference": float(difference.max()), "rms_difference": float(np.sqrt(np.mean(difference**2))),
            "max_abs_measured": float(np.max(np.abs(measured))), "max_abs_reference": float(np.max(np.abs(expected)))}


def difference_summary(delta, band):
    return {"exact_components": int(np.count_nonzero(delta == 0)), "outside_absolute_band": int((np.abs(delta) > band).sum()),
            "max_abs_difference": float(np.max(np.abs(delta)))}


def compare(measured_dir, cpu_groups, previous_arrays):
    record = json.loads((measured_dir / "split.json").read_bytes())
    cpu = json.loads((HERE / "cxcr4-force-breakdown.json").read_bytes())
    previous_path = HERE / "finer-cuda-result.json"
    previous = json.loads(previous_path.read_bytes())
    expected = previous["local_reference_replay"]
    require(sha(previous_path) == cpu["previous_receipt_sha256"] and sha(cpu_groups) == cpu["groups_npz_sha256"],
            "CPU control provenance differs")
    require(record["worker_sha256"] == sha(HERE / "cuda_reciprocal_split.py")
            and record["benchmark_sha256"] == previous["device"]["benchmark_sha256"]
            and record["amber_sha256"] == cpu["amber_input_sha256"]
            and record["frame_arrays_sha256"] == previous["static_forces"][0]["frame_arrays_sha256"]
            and record["mesh"] == cpu["mesh"] and record["alpha_per_nm"] == cpu["alpha_per_nm"]
            and record["constraints"] == cpu["constraints"] and record["atoms"] == cpu["atoms"]
            and record["force_unit"] == cpu["unit"] and record["openmm"] == cpu["openmm"], "worker or study inputs differ")
    cuda = record["platform"] == "CUDA"
    cuda_control, = [r for r in previous["static_forces"] if r["precision"] == "double"]
    require(record["platform"] in ("Reference", "CUDA") and record["precision"] == "double"
            and record["properties"] == (cuda_control["properties"] if cuda else {}), "different execution settings")
    with np.load(cpu_groups, allow_pickle=False) as groups:
        nonreciprocal = groups["bonds"] + groups["angles"] + groups["torsions"] + groups["direct_nonbonded"]
        reciprocal = groups["reciprocal_pme"]
    total = force(previous_arrays / "preflight/reference-double.npy", expected["candidate_sha256"])
    old_total = force(previous_arrays / cuda_control["file"], cuda_control["sha256"]) if cuda else total
    baselines = {"reciprocal": reciprocal, "nonreciprocal": nonreciprocal, "grouped_total": total, "original_total": total}
    arrays = {k: force(measured_dir / (k + ".npy"), record["force_sha256"][k]) for k in baselines}
    limits = expected["limits"]
    band = limits["force_component_absolute_kj_mol_nm"]
    results = {k: compare_force(arrays[k], b, limits) for k, b in baselines.items()}
    residual = arrays["grouped_total"] - (arrays["nonreciprocal"] + arrays["reciprocal"])
    # Test the signed-range wrapping hypothesis separately from ordinary float addition.
    period = float(2**32)
    periods = np.rint(residual / period)
    controls = {"current_original_minus_archived_total": difference_summary(arrays["original_total"] - old_total, band),
                "grouped_total_minus_current_original": difference_summary(arrays["grouped_total"] - arrays["original_total"], band),
                "grouped_total_minus_sum": difference_summary(residual, band),
                "after_nearest_multiple_of_2_to_32": difference_summary(residual - periods * period, band),
                "adjusted_components": int(np.count_nonzero(periods))}
    if not cuda:
        require(max(x["max_abs_difference"] for x in results.values()) <= cpu["reassembly_absolute_limit"]
                and record["empty_group_max_abs"] == 0 and max(record["reverse_order_max_abs_difference"].values()) == 0,
                "CPU group selection did not reproduce")
    return {"kind": "cxcr4-double-precision-reciprocal-split-v1", "measurement": record,
            "cpu_groups_sha256": cpu["groups_npz_sha256"], "previous_receipt_sha256": sha(previous_path),
            "archived_platform_total_sha256": cuda_control["sha256"] if cuda else expected["candidate_sha256"],
            "comparison_sha256": sha(Path(__file__)), "components": int(total.size),
            "diagnostic_component_absolute": band, "diagnostic_component_relative": limits["force_component_relative"],
            "same_mesh_comparisons": results, "controls_at_absolute_band": controls,
            "reciprocal_components_within_band_of_signed_2_to_31": int((np.abs(np.abs(arrays["reciprocal"]) - 2**31) <= band).sum())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("measured_dir", "cpu_groups", "previous_arrays"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.measured_dir, args.cpu_groups, args.previous_arrays), indent=2, allow_nan=False))
