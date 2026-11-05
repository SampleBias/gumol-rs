#!/usr/bin/env python3
"""Summarize the 2026-11-05 POPC diagnostics; not a membrane validation."""

import argparse
import json
import math
from pathlib import Path
import re

import numpy as np


def load(path):
    return json.loads(path.read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    args = parser.parse_args()
    results = []
    for i in (1, 2, 3):
        directory = args.run_dir / f"replica-{i}"
        conversion = load(directory / "whole-conversion.json")
        gro = load(directory / "whole-gro-conversion.json")
        comparison = load(directory / "whole-comparison.json")
        if not (conversion["amber_output_sha256"] == gro["input_sha256"]
                == comparison["coordinate_sha256"]):
            raise ValueError(f"replica {i}: inconsistent coordinate checksums")
        if conversion["atoms"] != 32512 or conversion["bonded_components"] != 5248:
            raise ValueError(f"replica {i}: unexpected topology")
        dynamics = np.loadtxt(directory / "dynamics.xvg", ndmin=2)
        if dynamics.shape != (11, 5) or not np.isfinite(dynamics).all():
            raise ValueError(f"replica {i}: malformed or nonfinite dynamics")
        if abs(dynamics[-1, 0] - 2.0) > 1e-9:
            raise ValueError(f"replica {i}: did not reach 2 ps")
        for name in ("whole-gumol.txt", "whole-openmm.txt", "whole-force.xvg"):
            with (directory / name).open() as handle:
                if name.endswith(".txt"):
                    energy = float(handle.readline().split()[1])
                    values = np.loadtxt(handle)
                else:
                    energy = 0.0
                    values = np.loadtxt(handle)
                if not math.isfinite(energy) or not np.isfinite(values).all():
                    raise ValueError(f"replica {i}: nonfinite {name}")
        processed = (directory / "processed.mdp").read_text()
        for key, value in (("gen-seed", 51100 + i), ("ld-seed", 52100 + i), ("nsteps", 1000)):
            if not re.search(rf"(?m)^{re.escape(key)}\s*=\s*{value}\s*$", processed):
                raise ValueError(f"replica {i}: wrong {key}")
        log = (directory / "run.log").read_text()
        speed = re.search(r"(?m)^Performance:\s+([\d.]+)", log)
        if not speed or not re.search(r"(?m)^\s*1000\s+2\.00000\s*$", log):
            raise ValueError(f"replica {i}: missing completion or performance record")
        gumol = comparison["comparisons"]["gumol"]
        energy = gumol["energy_difference_after_subtracting_water_bonded_kj_mol"]
        rms = gumol["force_component_rms_after_subtracting_water_bonded_kj_mol_nm"]
        maximum = gumol["max_atom_force_difference_kj_mol_nm"]
        if not all(math.isfinite(v) for v in (energy, rms, maximum)):
            raise ValueError(f"replica {i}: nonfinite comparison")
        results.append({"replica": i, "velocity_seed": 51100 + i,
                        "thermostat_seed": 52100 + i,
                        "coordinate_sha256": comparison["coordinate_sha256"],
                        "maximum_bond_A": conversion["maximum_bond_A"],
                        "restart_roundtrip_error_A": conversion["max_coordinate_roundtrip_error_A"],
                        "gro_roundtrip_error_nm": gro["max_coordinate_difference_nm"],
                        "gumol_vs_gromacs": gumol,
                        "openmm_vs_gromacs": comparison["comparisons"]["openmm"],
                        "water_harmonic_energy_kj_mol": comparison["water_harmonic_energy_kj_mol"],
                        "investigation_triggered": abs(energy) > 1 or rms > 0.01 or maximum > 0.2,
                        "temperature_min_max_K": [float(dynamics[:, 3].min()), float(dynamics[:, 3].max())],
                        "gromacs_short_run_reported_ns_per_day": float(speed.group(1))})
    if len({r["coordinate_sha256"] for r in results}) != 3:
        raise ValueError("replica endpoint coordinates are not distinct")
    first = args.run_dir / "replica-1"
    coarse_force = np.loadtxt(first / "whole-force-1e12.xvg")[1:]
    fine_force = np.loadtxt(first / "whole-force.xvg")[1:]
    if coarse_force.shape != fine_force.shape or not np.isfinite(coarse_force).all():
        raise ValueError("invalid mesh comparison")
    mesh_energy = float(np.loadtxt(first / "whole-components.xvg")[-1]
                        - np.loadtxt(first / "whole-components-1e12.xvg")[-1])
    grids = {}
    for spacing in ("0.35", "0.4", "0.5"):
        record = load(first / f"whole-comparison-{spacing}.json")
        if record["coordinate_sha256"] != results[0]["coordinate_sha256"]:
            raise ValueError("mesh-scan coordinates differ")
        grids[spacing] = record["comparisons"]["gumol"]
    timing = load(args.run_dir / "gumol-30step.json")
    if timing["status"] != "ok" or timing["completed_steps"] != 30:
        raise ValueError("Gumol timing run did not complete")
    print(json.dumps({"scope": "Shared-start 2 ps diagnostics; not production validation",
                      "prospective_gumol_vs_gromacs_triggers": {
                          "absolute_energy_kj_mol": 1, "force_component_rms_kj_mol_nm": 0.01,
                          "maximum_atom_force_kj_mol_nm": 0.2},
                      "replicas": results,
                      "gromacs_reference_1e14_minus_1e12_on_replica_1": {
                          "energy_kj_mol": mesh_energy,
                          "force_component_rms_kj_mol_nm": float(np.sqrt(np.mean((fine_force-coarse_force)**2)))},
                      "exploratory_gumol_mesh_spacing_A_on_replica_1": grids,
                      "gumol_30step_smoke": timing}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
