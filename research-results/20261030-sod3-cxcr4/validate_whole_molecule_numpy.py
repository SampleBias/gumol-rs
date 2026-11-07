#!/usr/bin/env python3
"""Compare a bounded synthetic reconstruction with an independent NumPy reference.

The fixture and tolerances were specified in the approved 07 Nov build plan
before inspecting results. This does not validate a study system or prove a
general periodic reconstruction algorithm.
"""

import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIXTURE = HERE / "fixtures" / "whole_molecule_reference.json"
EXAMPLE = ROOT / "examples" / "whole_molecule_reference.rs"
LIMITS = {
    "coordinates_angstrom": 1e-9,
    "bond_vectors_angstrom": 1e-9,
    "rmsd_angstrom": 1e-8,
    "rg_angstrom": 1e-8,
    "rmsf_angstrom": 1e-8,
    "trr_coordinates_angstrom": 1e-4,
}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def align(mobile, reference):
    """Independent row-vector Kabsch fit using NumPy SVD."""
    mobile_center = mobile.mean(axis=0)
    reference_center = reference.mean(axis=0)
    centered = mobile - mobile_center
    target = reference - reference_center
    left, _, right = np.linalg.svd(centered.T @ target)
    correction = np.eye(3)
    correction[2, 2] = 1.0 if np.linalg.det(left @ right) >= 0.0 else -1.0
    return centered @ left @ correction @ right + reference_center


def main():
    fixture = json.loads(FIXTURE.read_text())
    whole = np.asarray([frame["whole"] for frame in fixture["frames"]], dtype=float)
    masses = np.asarray(fixture["masses"], dtype=float)
    reference = whole[0]
    aligned = np.asarray([align(frame, reference) for frame in whole])
    expected_rmsd = np.sqrt(np.mean(np.sum((aligned - reference) ** 2, axis=2), axis=1))
    centers = np.average(whole, axis=1, weights=masses)
    expected_rg = np.sqrt(np.sum(masses[None, :] * np.sum((whole - centers[:, None, :]) ** 2, axis=2), axis=1) / masses.sum())
    mean = aligned.mean(axis=0)
    expected_rmsf = np.sqrt(np.mean(np.sum((aligned - mean) ** 2, axis=2), axis=0))
    command = ["cargo", "run", "--quiet", "--example", "whole_molecule_reference", "--", str(FIXTURE)]
    process = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, check=True)
    actual = json.loads(process.stdout)
    coordinates = np.asarray(actual["coordinates"], dtype=float)
    trr = np.asarray(actual["trr_coordinates"], dtype=float)
    metrics = np.asarray(actual["rmsd_rg"], dtype=float)
    bonds = np.asarray(fixture["bonds"], dtype=int)
    differences = {
        "coordinates_angstrom": float(np.max(np.abs(coordinates - whole))),
        "bond_vectors_angstrom": float(np.max(np.abs((coordinates[:, bonds[:, 1]] - coordinates[:, bonds[:, 0]]) - (whole[:, bonds[:, 1]] - whole[:, bonds[:, 0]])))),
        "rmsd_angstrom": float(np.max(np.abs(metrics[:, 0] - expected_rmsd))),
        "rg_angstrom": float(np.max(np.abs(metrics[:, 1] - expected_rg))),
        "rmsf_angstrom": float(np.max(np.abs(np.asarray(actual["rmsf"]) - expected_rmsf))),
        "trr_coordinates_angstrom": float(np.max(np.abs(trr - whole))),
    }
    passed = all(np.isfinite(value) and value <= LIMITS[name] for name, value in differences.items())
    record = {
        "schema_version": 1,
        "purpose": "synthetic orthorhombic reconstruction and observable comparison",
        "status": "passed" if passed else "failed",
        "fixture_sha256": sha256(FIXTURE),
        "rust_example_sha256": sha256(EXAMPLE),
        "reconstruction_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/reconstruct.rs"),
        "analysis_module_sha256": sha256(ROOT / "gumol-sim/src/analysis/mod.rs"),
        "alignment_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/kabsch.rs"),
        "geometry_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/geometry.rs"),
        "cell_source_sha256": sha256(ROOT / "gumol-core/src/sys/config/cells.rs"),
        "trajectory_source_sha256": sha256(ROOT / "gumol-core/src/sys/chfl.rs"),
        "reference_script_sha256": sha256(Path(__file__).resolve()),
        "numpy_version": np.__version__,
        "python_version": sys.version.split()[0],
        "rustc_version": subprocess.check_output(["rustc", "--version"], text=True).strip(),
        "cargo_version": subprocess.check_output(["cargo", "--version"], text=True).strip(),
        "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
        "command": command,
        "limits": LIMITS,
        "maximum_absolute_differences": differences,
        "limitations": "Two synthetic frames; no force-field, study-system, triclinic or independent MD-engine validation.",
    }
    print(json.dumps(record, indent=2, allow_nan=False))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
