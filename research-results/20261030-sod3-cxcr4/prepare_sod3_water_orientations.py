#!/usr/bin/env python3
"""Propose alternate water rotations; steric screening only, not QM/MD input.

Only water hydrogen coordinates are changed. A seeded search selects the
rotation with the largest minimum hydrogen-to-environment distance relative
to explicit heuristic cutoffs. These cutoffs are not an energy function and
do not validate a hydrogen bond, metal coordination, or protonation state.
"""

import argparse
import hashlib
import json
import math
import random
from pathlib import Path

import numpy as np

from audit_sod3_metal_conformers import atom


# Heuristic investigation thresholds in angstroms, not force-field parameters.
CUTOFFS = {"H": 1.8, "C": 1.6, "N": 1.4, "O": 1.4, "S": 1.7, "CU": 1.4, "ZN": 1.4}


def rotation(rng):
    q = np.asarray([rng.gauss(0, 1) for _ in range(4)])
    q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array([[1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)],
                     [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)],
                     [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)]])


def prepare(source_dir, output_dir, samples, seed):
    if samples < 1:
        raise ValueError("samples must be positive")
    manifest = json.loads((source_dir / "manifest.json").read_text())
    wet = [r for r in manifest["models"] if r["water_A2128"]]
    if len(wet) != 2 or len({r["copper_alternate"] for r in wet}) != 2:
        raise ValueError("expected one water-present model for each copper alternate")
    if output_dir.exists():
        raise FileExistsError(output_dir)
    output_dir.mkdir(parents=True, exist_ok=False)
    results = []
    for record in wet:
        source = source_dir / record["file"]
        raw = source.read_bytes()
        if hashlib.sha256(raw).hexdigest() != record["sha256"]:
            raise ValueError(f"source checksum mismatch: {source}")
        lines = raw.decode("ascii").splitlines()
        parsed = [(i, atom(line)) for i, line in enumerate(lines)
                  if line.startswith(("ATOM  ", "HETATM"))]
        water = [(i, a) for i, a in parsed if a["chain"] == "F" and a["residue"] == "HOH"
                 and a["resid"] == 2128]
        if {a["name"] for _, a in water} != {"O", "H1", "H2"} or len(water) != 3:
            raise ValueError("unexpected water atom identities")
        wat = {a["name"]: (i, a) for i, a in water}
        oxygen = np.asarray(wat["O"][1]["xyz"])
        original = np.asarray([wat[n][1]["xyz"] for n in ("H1", "H2")])
        vectors = original - oxygen
        environment = [a for _, a in parsed if not (a["chain"] == "F" and a["resid"] == 2128)]
        if any(a["element"].upper() not in CUTOFFS for a in environment):
            raise ValueError("unknown element in steric screening")
        coords = np.asarray([a["xyz"] for a in environment])
        cutoffs = np.asarray([CUTOFFS[a["element"].upper()] for a in environment])

        def score(hydrogens):
            distances = np.linalg.norm(hydrogens[:, None, :] - coords[None, :, :], axis=2)
            return float(np.min(distances / cutoffs))

        before = score(original)
        best, best_score = original, before
        rng = random.Random(seed)
        for _ in range(samples):
            candidate = vectors @ rotation(rng).T + oxygen
            candidate_score = score(candidate)
            if candidate_score > best_score:
                best, best_score = candidate, candidate_score
        if best_score <= 1.0:
            raise ValueError(f"no candidate clears the declared steric thresholds for {source}")
        for name, xyz in zip(("H1", "H2"), best):
            index = wat[name][0]
            line = lines[index]
            lines[index] = line[:30] + "".join(f"{v:8.3f}" for v in xyz) + line[54:]
        filename = record["file"].replace(".pdb", "-steric-rotation.pdb")
        destination = output_dir / filename
        encoded = ("\n".join(lines) + "\n").encode("ascii")
        with destination.open("xb") as handle:
            handle.write(encoded)
        # Audit the serialized geometry, since PDB coordinates are rounded.
        regenerated = [atom(line) for line in encoded.decode("ascii").splitlines()
                       if line.startswith(("ATOM  ", "HETATM"))]
        actual_water = {a["name"]: a for a in regenerated if a["chain"] == "F"
                        and a["residue"] == "HOH" and a["resid"] == 2128}
        actual = np.asarray([actual_water[n]["xyz"] for n in ("H1", "H2")])
        if score(actual) <= 1.0:
            raise ValueError("PDB rounding caused a steric threshold to be crossed")
        old_lengths = [np.linalg.norm(v) for v in vectors] + [np.linalg.norm(vectors[0]-vectors[1])]
        new_vectors = actual - oxygen
        new_lengths = [np.linalg.norm(v) for v in new_vectors] + [np.linalg.norm(new_vectors[0]-new_vectors[1])]
        if max(abs(a-b) for a, b in zip(old_lengths, new_lengths)) > 0.003:
            raise ValueError("water geometry changed beyond PDB precision")
        # Every source line except the two hydrogen coordinate fields must match.
        changed = {wat[name][0] for name in ("H1", "H2")}
        if any(lines[i] != line for i, line in enumerate(raw.decode("ascii").splitlines()) if i not in changed):
            raise ValueError("unexpected changes outside the water hydrogens")
        hh_distances = np.linalg.norm(actual[:, None, :] - coords[None, :, :], axis=2)
        h_indices = [i for i, a in enumerate(environment) if a["element"].upper() == "H"]
        results.append({"file": filename, "sha256": hashlib.sha256(encoded).hexdigest(),
                        "source_file": record["file"], "source_sha256": record["sha256"],
                        "copper_alternate": record["copper_alternate"],
                        "initial_minimum_normalized_distance": before,
                        "selected_minimum_normalized_distance": score(actual),
                        "nearest_environment_hydrogen_A": float(np.min(hh_distances[:, h_indices])),
                        "max_water_distance_change_A": max(abs(a-b) for a, b in zip(old_lengths, new_lengths))})
    summary = {"scope": "Steric-only candidate water rotations, not optimized QM or MD structures",
               "samples_per_model": samples, "random_seed": seed, "cutoffs_A": CUTOFFS,
               "method": "maximize smallest water-H/environment distance divided by element cutoff",
               "limitations": "No energies, metal coordination, hydrogen-bond directionality or occupancy validation",
               "models": results}
    (output_dir / "manifest.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--samples", type=int, default=1024)
    parser.add_argument("--seed", type=int, default=20261105)
    args = parser.parse_args()
    print(json.dumps(prepare(args.source_dir, args.output_dir, args.samples, args.seed), indent=2))


if __name__ == "__main__":
    main()
