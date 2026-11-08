#!/usr/bin/env python3
"""Post-hoc diagnostic: restoring one out-of-cutoff Coulomb exclusion."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import validate_phase02_bonded_forces as bonded
import validate_phase02_amber_lj as lj
import validate_phase02_amber_ewald_pairs as pairs

ROOT, GATE = bonded.ROOT, bonded.GATE
FIXTURE = GATE / "amber-ewald-pairs-outside-fixture.json"
PROTOCOL = GATE / "AMBER_EWALD_OUTSIDE_PROTOCOL.md"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", required=True, type=Path)
    args = parser.parse_args()
    executable = args.gumol.resolve(strict=True)
    executable_hash = bonded.sha(executable)
    fixture = json.loads(FIXTURE.read_text())
    position, charges = fixture["frames_nm"][0], fixture["charges_e"]
    # Bare Coulomb supplies an independent scale estimate, not an exact
    # finite-cutoff Ewald reference. Both systems have identical charges.
    vector = [position[0][i] - position[4][i] for i in range(3)]
    radius = math.sqrt(sum(x*x for x in vector))
    if radius <= 1.0:
        raise ValueError("the diagnostic pair must exceed the 1 nm cutoff")
    coulomb_k = 138.935456  # kJ mol^-1 nm e^-2, reference convention
    multiplier = coulomb_k * charges[0] * charges[4]
    expected_energy = multiplier / radius
    expected_force = [multiplier * x / radius**3 for x in vector]
    env = {k: v for k, v in os.environ.items() if not k.startswith("LD_")}
    env.update(OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    source_files = [FIXTURE, PROTOCOL, Path(__file__).resolve(), Path(pairs.__file__).resolve(), Path(lj.__file__).resolve(), Path(bonded.__file__).resolve(), ROOT / "examples/phase2_amber_ewald.rs", ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-input/Cargo.toml", ROOT / "gumol-core/Cargo.toml"]
    source_files += sorted((ROOT / "gumol-core/src").rglob("*.rs")) + sorted((ROOT / "gumol-input/src").rglob("*.rs"))
    pins = {str(p.relative_to(ROOT)): bonded.sha(p) for p in source_files}
    with tempfile.TemporaryDirectory(prefix="gumol-ewald-exclusion-diagnostic-") as directory:
        work = Path(directory)
        (work / "frame.inpcrd").write_text(lj.inpcrd(position))
        outputs, inputs = {}, {}
        for name, removed in [("excluded", False), ("restored", True)]:
            top = work / f"{name}.prmtop"
            top.write_text(pairs.amber_topology(charges, 1.2, removed))
            inputs[top.name] = bonded.sha(top)
            process = subprocess.run([str(executable), top.name, "frame.inpcrd"], cwd=work, env=env, text=True, capture_output=True, timeout=120, check=True)
            outputs[name] = json.loads(process.stdout)
            pairs.validate_gumol(outputs[name])
        inputs["frame.inpcrd"] = bonded.sha(work / "frame.inpcrd")
    if bonded.sha(executable) != executable_hash or any(bonded.sha(ROOT / path) != digest for path, digest in pins.items()):
        raise ValueError("sources or executable changed")
    actual_energy = outputs["restored"]["coulomb_energy_kj_mol"] - outputs["excluded"]["coulomb_energy_kj_mol"]
    actual_force = [outputs["restored"]["forces_kj_mol_nm"][0][i] - outputs["excluded"]["forces_kj_mol_nm"][0][i] for i in range(3)]
    report = {"schema_version": 1, "purpose": "post-hoc out-of-cutoff exclusion sensitivity diagnostic", "fixture_pair_zero_based": [0, 4], "distance_nm": radius,
              "coulomb_constant_kj_mol_nm_e2": coulomb_k, "bare_pair_energy_kj_mol": expected_energy,
              "bare_pair_force_on_atom_0_kj_mol_nm": expected_force,
              "observed_energy_change_kj_mol": actual_energy, "observed_force_change_kj_mol_nm": actual_force,
              "results": outputs, "generated_input_sha256": inputs, "input_sha256": pins, "gumol_executable_sha256": executable_hash,
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "interpretation": "The bare Coulomb value is a scale estimate, not the exact finite-cutoff Ewald correction, a full periodic reference, or independent application validation.",
              "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/diagnose_phase02_ewald_outside.py", "--gumol", "target/release/examples/phase2_amber_ewald"]}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
