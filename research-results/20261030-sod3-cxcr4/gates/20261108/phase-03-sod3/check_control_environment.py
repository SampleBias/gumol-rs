#!/usr/bin/env python3
"""Compare matched first-shell forces in the reference and N180A/R186A second shells."""

import argparse
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from metal_cluster import BOHR_A, DATA, Z, read_geometry
from relax_metal_cluster import ElectronicModel

SECOND_SHELL_SHA = "cfcf7cfc9f7117203a5142f90c9ce5d9bb89f206082ef00c49bd9f8047e49ad5"
SITES = ("225.CU", "226.ZN", "127.OD1", "127.OD2", "113.NE2")


def relax_water(model, coords, count):
    from scipy.optimize import minimize
    pos = coords.copy()/BOHR_A
    water = slice(count-3, count)
    def objective(flat):
        pos[water] = flat.reshape(3,3)
        energy, gradient = model.evaluate(pos)
        return energy,gradient[water].ravel()
    initial,_ = objective(pos[water].ravel())
    trial = minimize(objective,pos[water].ravel(),jac=True,method="L-BFGS-B",
                     options={"gtol":2.e-4,"ftol":0.,"maxiter":250,"maxls":40})
    energy,gradient = objective(trial.x)
    if not trial.success or abs(gradient).max() > 2.e-4 or energy > initial:
        raise ValueError(f"water-only relaxation failed: {trial.message}")
    return pos*BOHR_A, {"iterations":trial.nit,"energy_change_Eh":energy-initial,
                        "max_water_gradient_Eh_per_bohr":float(abs(gradient).max())}


def compare(path, move_water=False):
    cluster, optimized, digest = read_geometry(path)
    if move_water and not cluster.water:
        raise ValueError("water-only relaxation requires a hydrated starting geometry")
    data = (DATA / "second-shell.json").read_bytes()
    if sha(data) != SECOND_SHELL_SHA:
        raise ValueError("second-shell input checksum mismatch")
    groups = json.loads(data)["fragments"]
    observations, forces = {}, {}
    for name in ("reference", "control"):
        parts = groups[name]
        labels = list(cluster.labels) + [s for fragment in parts for s in fragment["labels"]]
        elements = list(cluster.elements) + [s for fragment in parts for s in fragment["elements"]]
        extra = np.concatenate([fragment["coords_A"] for fragment in parts])
        coords = np.vstack((optimized, extra))
        charge = 2 + sum(fragment["formal_charge"] for fragment in parts)
        electrons = sum(Z[s] for s in elements) - charge
        if electrons % 2 != cluster.unpaired:
            raise ValueError("electron parity mismatch")
        model = ElectronicModel(elements, coords, charge, cluster.unpaired)
        change = None
        if move_water:
            coords, change = relax_water(model, coords, len(cluster.labels))
            wid = labels.index("2128.O")
            oxygen = coords[wid]
            change.update(final_water_xyz_A=coords[wid:wid+3].tolist(),
                          water_O_displacement_A=float(np.linalg.norm(oxygen-optimized[wid])),
                          Cu_water_O_A=float(np.linalg.norm(oxygen-coords[labels.index("225.CU")])),
                          OH_lengths_A=np.linalg.norm(coords[wid+1:wid+3]-oxygen,axis=1).tolist())
        sep = np.linalg.norm(coords[:len(cluster.labels), None] - extra[None, :], axis=-1)
        j, k = np.unravel_index(sep.argmin(), sep.shape)
        _, grad = model.evaluate(coords / BOHR_A)
        forces[name] = -grad[:len(cluster.labels)]
        observations[name] = {"atoms": len(labels), "electrons": electrons, "formal_charge": charge,
                              "shortest_interfragment_contact_A": float(sep[j, k]),
                              "closest_atoms": [labels[j], labels[len(cluster.labels)+k]],
                              "site_forces_Eh_per_bohr": {s: (-grad[labels.index(s)]).tolist() for s in SITES}}
        if change is not None:
            observations[name]["water_relaxation"] = change
    delta = forces["control"] - forces["reference"]
    return {"first_shell_input_sha256": digest, "second_shell_input_sha256": SECOND_SHELL_SHA,
            "state": cluster.state, "water": cluster.water, "start": cluster.start,
            "groups": observations, "control_minus_reference_force_norms_Eh_per_bohr": {
                s: float(np.linalg.norm(delta[cluster.labels.index(s)])) for s in SITES}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("relaxation", type=Path)
    parser.add_argument("--relax-water",action="store_true")
    args = parser.parse_args()
    print(json.dumps(compare(args.relaxation,args.relax_water),indent=2,allow_nan=False))
