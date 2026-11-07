#!/usr/bin/env python3
"""Exhaustive independent reference for bounded synthetic assembly imaging."""

import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIXTURE = HERE / "fixtures/assembly_imaging_reference.json"
PROTOCOL = HERE / "gates/20261107/assembly-imaging/REFERENCE_PROTOCOL.md"
LIMITS = {"coordinates_angstrom": 1e-9, "link_vectors_angstrom": 1e-9, "rg_angstrom": 1e-8}
MARGIN = 1e-10
IMAGES = np.asarray(list(itertools.product((-1, 0, 1), repeat=3)), dtype=float)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def oracle(fixture, case):
    """Enumerate complete placements, not a graph traversal or rounding rule."""
    lengths = np.asarray(fixture["cell"], dtype=float)
    anchors = np.asarray(case["anchors"], dtype=float)
    offset = np.asarray(fixture["bond_offset"], dtype=float)
    if lengths.shape != (3,) or np.any(lengths <= 0) or anchors.ndim != 2 or anchors.shape[1] != 3:
        raise ValueError("invalid reference geometry")
    if not np.isfinite(anchors).all() or np.any(anchors < 0) or np.any(anchors >= lengths):
        raise ValueError("reference anchors must be finite and wrapped in one cell")
    members = [int(atom) // 2 for atom in case["members"]]
    root = int(case["root"]) // 2
    if not 2 <= len(members) <= 4 or len(set(members)) != len(members) or root not in members or min(members) < 0 or max(members) >= len(anchors):
        raise ValueError("unsupported reference membership")
    raw = np.empty((2 * len(anchors), 3), dtype=float)
    raw[::2] = anchors
    raw[1::2] = (anchors + offset) % lengths
    whole = raw.copy()
    for molecule in members:
        bond_candidates = raw[2 * molecule + 1] + IMAGES * lengths - raw[2 * molecule]
        distances = np.linalg.norm(bond_candidates, axis=1)
        allowed = bond_candidates[(distances > MARGIN) & (distances < fixture["max_bond"] - MARGIN)]
        if len(allowed) != 1:
            return {"outcome": "reject", "candidate_count": 0}
        whole[2 * molecule + 1] = raw[2 * molecule] + allowed[0]
    free = [member for member in sorted(members) if member != root]
    choices = np.asarray(list(itertools.product(range(len(IMAGES)), repeat=len(free))), dtype=int)
    shifts = np.zeros((len(choices), len(anchors), 3), dtype=float)
    for i, molecule in enumerate(free):
        shifts[:, molecule, :] = IMAGES[choices[:, i]] * lengths
    valid = np.ones(len(choices), dtype=bool)
    seen = set()
    for first, second, bound in case["links"]:
        first, second = int(first), int(second)
        if first < 0 or second < 0 or first >= len(raw) or second >= len(raw):
            raise ValueError("link index out of range")
        if first // 2 not in members or second // 2 not in members or first // 2 == second // 2:
            raise ValueError("unsupported reference link")
        pair = tuple(sorted((first, second)))
        if pair in seen or not np.isfinite(bound) or not 0 < bound < min(lengths) / 2:
            raise ValueError("invalid reference link bound or duplicate")
        seen.add(pair)
        delta = whole[second] + shifts[:, second // 2] - whole[first] - shifts[:, first // 2]
        distance = np.linalg.norm(delta, axis=1)
        valid &= (distance > MARGIN) & (distance < bound - MARGIN)
    solutions = np.flatnonzero(valid)
    if len(solutions) != 1:
        return {"outcome": "reject", "candidate_count": int(len(solutions))}
    for molecule in members:
        whole[2 * molecule:2 * molecule + 2] += shifts[solutions[0], molecule]
    selected = np.asarray([atom for molecule in sorted(members) for atom in (2 * molecule, 2 * molecule + 1)])
    masses = np.asarray([12.0 + atom // 2 if atom % 2 == 0 else 14.0 + atom // 2 for atom in selected])
    center = np.average(whole[selected], axis=0, weights=masses)
    rg = np.sqrt(np.sum(masses * np.sum((whole[selected] - center) ** 2, axis=1)) / masses.sum())
    return {"outcome": "accept", "candidate_count": 1, "coordinates": whole, "rg": float(rg)}


def compare(fixture, output):
    cases = fixture["cases"]
    observations = output["cases"]
    if len(cases) != len(observations) or len({case["id"] for case in cases}) != len(cases):
        raise ValueError("case count or identifiers are invalid")
    records = []
    maxima = dict.fromkeys(LIMITS, 0.0)
    for case, observation in zip(cases, observations):
        if observation["id"] != case["id"] or observation["source_unchanged"] is not True:
            raise ValueError("case identity or source immutability check failed")
        reference = oracle(fixture, case)
        result = observation["result"]
        if reference["outcome"] != case["expected"] or result["outcome"] != reference["outcome"]:
            raise ValueError(f"acceptance mismatch for {case['id']}: {reference['outcome']} vs {result['outcome']}")
        differences = None
        if reference["outcome"] == "accept":
            actual = np.asarray(result["coordinates"], dtype=float)
            expected = reference["coordinates"]
            if actual.shape != expected.shape or not np.isfinite(actual).all() or not np.isfinite(result["rg"]):
                raise ValueError("non-finite or malformed assembly output")
            pairs = np.asarray([[a, b] for a, b, _ in case["links"]], dtype=int)
            differences = {
                "coordinates_angstrom": float(np.max(np.abs(actual - expected))),
                "link_vectors_angstrom": float(np.max(np.abs((actual[pairs[:, 1]] - actual[pairs[:, 0]]) - (expected[pairs[:, 1]] - expected[pairs[:, 0]])))),
                "rg_angstrom": float(abs(result["rg"] - reference["rg"])),
            }
            for name, difference in differences.items():
                if not np.isfinite(difference) or difference > LIMITS[name]:
                    raise ValueError(f"{case['id']} {name} difference {difference} exceeds {LIMITS[name]}")
                maxima[name] = max(maxima[name], difference)
        records.append({"id": case["id"], "outcome": reference["outcome"], "reference_candidate_count": reference["candidate_count"], "differences": differences})
    return records, maxima


def main():
    fixture = json.loads(FIXTURE.read_text())
    command = ["cargo", "run", "--quiet", "--example", "assembly_imaging_reference", "--", str(FIXTURE)]
    process = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, check=True)
    cases, differences = compare(fixture, json.loads(process.stdout))
    record = {
        "schema_version": 1,
        "status": "passed",
        "purpose": "independent exhaustive synthetic multicomponent image comparison",
        "fixture_sha256": sha256(FIXTURE), "protocol_sha256": sha256(PROTOCOL),
        "reference_script_sha256": sha256(Path(__file__).resolve()),
        "rust_example_sha256": sha256(ROOT / "examples/assembly_imaging_reference.rs"),
        "assembly_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/assembly.rs"),
        "reconstruction_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/reconstruct.rs"),
        "analysis_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/mod.rs"),
        "geometry_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/geometry.rs"),
        "cell_source_sha256": sha256(ROOT / "gumol-core/src/sys/config/cells.rs"),
        "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
        "rustc_version": subprocess.check_output(["rustc", "--version"], text=True).strip(),
        "cargo_version": subprocess.check_output(["cargo", "--version"], text=True).strip(),
        "python_version": sys.version.split()[0], "numpy_version": np.__version__,
        "command": command, "limits": LIMITS, "oracle_exclusion_margin_angstrom": MARGIN,
        "cases": cases, "maximum_absolute_differences": differences,
        "limitations": "Synthetic static fixtures only; bounded image enumeration, no independent MD engine, triclinic, study assembly, dynamics or periodic SASA validation.",
    }
    print(json.dumps(record, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
