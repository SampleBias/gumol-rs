"""Verify every retained request against the pinned same-frame CPU controls."""
import argparse
import json
from pathlib import Path

import numpy as np

from compare_reciprocal_split import force, require, sha
from reciprocal_read_order import INTERVENING


HERE = Path(__file__).resolve().parent
SPLIT = HERE / "cuda-reciprocal-split-result.json"


def error_counts(array, reference, absolute, relative):
    with np.errstate(invalid="ignore", over="ignore"):
        difference = np.abs(array - reference)
        finite = np.isfinite(difference)
        failed = ~finite | (difference > absolute + relative * np.abs(reference))
    return {"failed_components": int(failed.sum()), "failed_atoms": int(failed.any(axis=1).sum()),
            "nonfinite_differences": int((~finite).sum()),
            "max_finite_abs_difference": float(np.max(difference[finite])) if finite.any() else None}


def compare(directory, prior_cpu, engine):
    prior = json.loads(SPLIT.read_bytes())
    cpu = prior["local_reference_preflight"]["measurement"]
    old = cpu if engine == "Reference" else prior["measurement"]
    baselines = {k: force(prior_cpu / (k + ".npy"), pin) for k, pin in cpu["force_sha256"].items()}
    baselines["empty"] = np.zeros_like(baselines["reciprocal"])
    absolute, relative = prior["diagnostic_component_absolute"], prior["diagnostic_component_relative"]
    cases = list(INTERVENING) if engine == "CUDA" else ["prior_order"]
    rows = {}
    sources = {}
    for case in cases:
        receipt = directory / (case + ".json")
        record = json.loads(receipt.read_bytes())
        require(record["case"] == case and record["worker_sha256"] == sha(HERE / "reciprocal_read_order.py")
                and record["engine"] == engine and record["properties"] == old["properties"]
                and record["openmm"] == cpu["openmm"] and record["mesh"] == cpu["mesh"]
                and record["frame_arrays_sha256"] == cpu["frame_arrays_sha256"] and record["amber_sha256"] == cpu["amber_sha256"]
                and record["benchmark_sha256"] == cpu["benchmark_sha256"] and record["alpha_per_nm"] == cpu["alpha_per_nm"]
                and record["force_unit"] == cpu["force_unit"], "different experiment inputs")
        expected = [("original", "all")] + [("split", r) for r in ("reciprocal", *INTERVENING[case], "reciprocal")]
        require([(r["context"], r["request"]) for r in record["reads"]] == expected, "force requests differ")
        sources[case] = {"receipt_sha256": sha(receipt), "gpu": record["gpu"], "numpy": record["numpy"]}
        first = None
        rows[case] = []
        for r in record["reads"]:
            key = r["request"]
            if key == "all":
                key = "original_total" if r["context"] == "original" else "grouped_total"
            path = directory / (r["sha256"] + ".npy")
            require(sha(path) == r["sha256"], "returned array checksum differs")
            array = np.load(path, allow_pickle=False)
            require(array.shape == baselines[key].shape and array.dtype == np.float64, "unexpected force array")
            result = {**r, "vs_cpu": error_counts(array, baselines[key], absolute, relative),
                      "matches_prior_platform_array": r["sha256"] == old["force_sha256"][key] if key != "empty" else None}
            if key == "reciprocal":
                if first is None:
                    first = array
                result["vs_first_at_absolute_band"] = error_counts(array, first, absolute, 0)
                result["exactly_equal_to_first"] = bool(np.array_equal(array, first))
            if engine == "Reference":
                require(result["vs_cpu"]["nonfinite_differences"] == 0 and result["vs_cpu"]["max_finite_abs_difference"] <= 1e-8,
                        "CPU control did not reproduce")
            rows[case].append(result)
    return {"kind": "cxcr4-reciprocal-request-order-v1", "platform": engine, "components": int(baselines["reciprocal"].size),
            "absolute_band_kj_mol_nm": absolute, "relative_band": relative, "prior_split_receipt_sha256": sha(SPLIT),
            "worker_sha256": sha(HERE / "reciprocal_read_order.py"), "comparison_sha256": sha(Path(__file__)),
            "case_sources": sources, "cases": rows}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("prior_cpu", type=Path)
    p.add_argument("--platform", required=True, choices=("Reference", "CUDA"))
    a = p.parse_args()
    print(json.dumps(compare(a.directory, a.prior_cpu, a.platform), indent=2, allow_nan=False))
