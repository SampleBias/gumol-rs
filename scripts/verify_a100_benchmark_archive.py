#!/usr/bin/env python3
"""Validate archived A100 receipts against their manifests and canonical table rows."""
import argparse
import asyncio
import json
from pathlib import Path

import numpy as np
from study_attempt import read, sha


def verify_archive(root, mode):
    base = root.resolve(strict=True)
    manifest = read(base / f"{mode}.sha256.json")
    for relative, digest in manifest["files_sha256"].items():
        path = (base / relative).resolve(strict=True)
        if not path.is_relative_to(base) or sha(path) != digest:
            raise ValueError(f"Archive mismatch: {relative}")
    return len(manifest["files_sha256"])


async def verify_benchmark(root, record_trajectory):
    import qualia

    ablation = read(root / "ablation.json")
    reported = ablation["rows"]
    arms = {row["arm"]: read(root / row["arm"] / "arm.json") for row in reported}
    snapshot = await qualia.table("protein-throughput-benchmarks").read()
    observed = {row["arm"]: row for row in snapshot["rows"] if row["arm"] in arms}
    if any(observed[row["arm"]][field] != value for row in reported for field, value in row.items()):
        raise ValueError("Runtime table does not match archived timing records")
    a100_cross_thread_trr_byte_identical = len({arm["trr_sha256"] for arm in arms.values()}) == 1
    if a100_cross_thread_trr_byte_identical != ablation["comparison"]["trajectory_byte_identical"]:
        raise ValueError("Trajectory digest comparison disagrees with arm receipts")
    if record_trajectory:
        receipt = await qualia.add_evidence(
            "a100_cross_thread_trr_byte_identical",
            description="The two archived CXCR4 reference A100 timing arms produced identical TRR SHA-256 digests.",
            recall_priority="medium",
        )
        print(json.dumps(receipt))
    one, multi = sorted(observed.values(), key=lambda row: row["threads"])
    print(json.dumps(dict(rows=[one, multi], speedup=multi["ns_per_day"] / one["ns_per_day"],
                          trr_byte_identical=a100_cross_thread_trr_byte_identical)))


async def verify_force(root, record_force_repeat):
    import qualia

    work = root / "e343k_force"
    result = read(work / "force-comparison.json")
    expected_shape = (result["atoms"], 3)
    reference = np.load(work / "openmm-reference.npy", allow_pickle=False)
    native = np.fromfile(work / "gpu_measure/forces-1.f64le", dtype="<f8").reshape(expected_shape)
    a100_force_reads_byte_identical = (
        sha(work / "gpu_measure/forces-1.f64le") == sha(work / "gpu_measure/forces-2.f64le"))
    if (reference.shape != expected_shape or not np.isfinite(reference).all() or not np.isfinite(native).all()
            or not a100_force_reads_byte_identical):
        raise ValueError("Archived force arrays differ from the compatibility and repeatability checks")
    if record_force_repeat:
        receipt = await qualia.add_evidence(
            "a100_force_reads_byte_identical",
            description="Two archived forces from strict A100 reads of the audited E343K NVT endpoint share the same SHA-256.",
            recall_priority="medium",
        )
        print(json.dumps(receipt))
    threshold = 0.01 + 1e-4 * np.abs(reference)
    error = np.abs(native - reference)
    if int(np.sum(error > threshold)) != result["components_over_tolerance"]:
        raise ValueError("Archived force threshold count differs from the result")
    snapshot = await qualia.table("a100-cxcr4-endpoint-force-checks").read()
    reference_mesh = "x".join(map(str, result["reference_grid"]))
    (row,) = [row for row in snapshot["rows"] if row["reference_mesh"] == reference_mesh]
    if any(row[field] != result[field] for field in ("atoms", "force_gate_passed", "components_over_tolerance",
                                                    "rms_component_error_kj_mol_nm", "max_fraction_of_tolerance")):
        raise ValueError("Runtime force table does not match archived results")
    print(json.dumps(dict(table_id=snapshot["table_id"], row=row, convergence=result["reference_convergence"])))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("mode", choices=("ablation", "force", "smoke"))
    parser.add_argument("--record-trajectory", action="store_true")
    parser.add_argument("--record-force-repeat", action="store_true")
    parser.add_argument("--hashes-only", action="store_true", help="check file digests without accessing Qualia")
    args = parser.parse_args()
    print(f"Verified {verify_archive(args.root, args.mode)} archived files")
    if args.hashes_only:
        return
    if args.mode == "ablation":
        asyncio.run(verify_benchmark(args.root, args.record_trajectory))
    elif args.mode == "force":
        asyncio.run(verify_force(args.root, args.record_force_repeat))


if __name__ == "__main__":
    main()
