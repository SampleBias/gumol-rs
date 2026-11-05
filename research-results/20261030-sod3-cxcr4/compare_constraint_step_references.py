#!/usr/bin/env python3
"""Explore one impulse-average convention against saved GROMACS tensors.

This is not an acceptance test: averaging two reported GROMACS pressure
samples is not established to be equivalent to a step-averaged impulse
virial. The two engines also use different constraint algorithms. No
production pressure or barostat is changed by this comparison.
"""

import hashlib
import json
from pathlib import Path

import numpy as np

from constraint_step_impulses import step
from constraint_virial_prototype import KJ_MOL_NM3_TO_BAR


def main():
    folder = Path(__file__).parent / "gates/20261105/dispersion"
    paths = [folder / "water-initial-snapshot.json", folder / "water-constraint-prototype.json"]
    raw = [path.read_bytes() for path in paths]
    state, references = [json.loads(item) for item in raw]
    mass = np.asarray(state["masses_u"])
    v0 = np.asarray(state["velocities_nm_ps"])
    kinetic0 = np.einsum("a,ai,aj->ij", mass, v0, v0)
    results = []
    for sample in references["timestep_results"]:
        result = step(state, sample["dt_fs"] / 1000, state["nonconstraint_forces_kj_mol_nm"])
        v1 = np.asarray(result["velocities_nm_ps"])
        kinetic1 = np.einsum("a,ai,aj->ij", mass, v1, v1)
        tensor = (0.5 * (kinetic0 + kinetic1) + np.asarray(result["candidate_step_average_virial_kj_mol"]))
        tensor *= KJ_MOL_NM3_TO_BAR / np.prod(state["box_nm"])
        gmx = (np.asarray(sample["gromacs_pressure_tensor_bar"])
               + np.asarray(sample["final_step"]["gromacs_pressure_tensor_bar"])) / 2
        results.append({"dt_fs": sample["dt_fs"],
                        "candidate_kinetic_plus_constraint_tensor_bar": tensor.tolist(),
                        "mean_of_saved_gromacs_endpoint_tensors_bar": gmx.tolist(),
                        "max_absolute_tensor_difference_bar": float(np.max(np.abs(tensor - gmx))),
                        "max_final_radial_velocity_nm2_ps": result["max_radial_velocity_nm2_ps"]})
    print(json.dumps({"scope": "Exploratory comparison; conventions not established equivalent; not validation",
                      "inputs_sha256": {p.name: hashlib.sha256(d).hexdigest() for p, d in zip(paths, raw)},
                      "kinetic_convention": "mean of initial and final kinetic tensors",
                      "gromacs_convention": "arithmetic mean of saved endpoint tensors; time semantics unresolved",
                      "results": results}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
