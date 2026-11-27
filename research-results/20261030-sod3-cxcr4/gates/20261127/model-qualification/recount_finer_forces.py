"""Recount a downloaded force array against the archived Phase 7 reference."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


PROOF = Path(__file__).resolve().parents[2] / "20261126/phase-07-qualification/cxcr4-conditioned-force-refinement.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compare(reference, candidate):
    proof = json.loads(PROOF.read_bytes())
    ref_pin = sha(reference)
    if ref_pin != proof["stages"]["refined"]["force_sha256"]:
        raise ValueError("reference checksum differs")
    ref, test = (np.load(p, allow_pickle=False) for p in (reference, candidate))
    if ref.shape != (266965, 3) or test.shape != ref.shape or not all(np.isfinite(a).all() for a in (ref, test)):
        raise ValueError("unexpected shape or nonfinite forces")
    error = np.abs(test - ref)
    comparisons = {}
    for key in ("force_component", "reference_force_convergence"):
        limits = proof["force_limits"]
        tolerance = limits[key + "_absolute_kj_mol_nm"] + limits[key + "_relative"] * np.abs(ref)
        outside = error > tolerance
        ratio = error / tolerance
        atom, axis = np.unravel_index(np.argmax(ratio), ref.shape)
        comparisons[key] = {"failed_components": int(outside.sum()), "failed_atoms": int(outside.any(axis=1).sum()),
                            "worst_atom_one_based": int(atom + 1), "axis": "xyz"[axis],
                            "error_kj_mol_nm": float(error[atom, axis]), "tolerance_kj_mol_nm": float(tolerance[atom, axis]),
                            "worst_ratio": float(ratio[atom, axis])}
    return {"candidate_sha256": sha(candidate), "reference_sha256": ref_pin, "components": int(ref.size),
            "reference_grid": proof["stages"]["refined"]["grid"], "reference_receipt_sha256": sha(PROOF),
            "limits": proof["force_limits"], "comparisons": comparisons}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.reference, args.candidate), indent=2, allow_nan=False))
