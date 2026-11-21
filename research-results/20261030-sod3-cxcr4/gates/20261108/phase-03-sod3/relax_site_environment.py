#!/usr/bin/env python3
"""Relax chain A with explicit second-shell fragments in continuum water."""

import argparse
import json
from importlib.metadata import version

import numpy as np

from audit_sequence_panel import sha
from check_control_environment import SECOND_SHELL_SHA
from metal_cluster import BOHR_A, DATA, STATES, Z, read_geometry
from relax_metal_cluster import ElectronicModel, TOL


def environment(state, group, wet):
    treatment = "wet" if wet else "dry"
    model, first, digest = read_geometry(DATA/"results"/f"{state}-{treatment}-crystal.json")
    data = (DATA/"second-shell.json").read_bytes()
    if sha(data) != SECOND_SHELL_SHA:
        raise ValueError("second-shell input changed")
    fragments = json.loads(data)["fragments"][group]
    inputs = {"first_shell": digest, "second_shell": SECOND_SHELL_SHA}
    if wet:
        data = (DATA/"results"/f"control-water-{state}.json").read_bytes()
        water = json.loads(data)
        if water["first_shell_input_sha256"] != digest or water["second_shell_input_sha256"] != SECOND_SHELL_SHA:
            raise ValueError("water start belongs to different fragments")
        first[-3:] = water["groups"][group]["water_relaxation"]["final_water_xyz_A"]
        inputs["relaxed_water_start"] = sha(data)
    coords = np.vstack([first] + [f["coords_A"] for f in fragments])
    labels = list(model.labels) + [label for f in fragments for label in f["labels"]]
    elements = list(model.elements) + [element for f in fragments for element in f["elements"]]
    free = np.zeros(len(labels), dtype=bool)
    free[:len(first)] = model.movable
    charge = 2 + sum(f["formal_charge"] for f in fragments)
    return model, inputs, labels, elements, coords, free, charge


def calculate(state, group, wet):
    from scipy.optimize import minimize
    model, inputs, labels, elements, coords, free, charge = environment(state, group, wet)
    calc = ElectronicModel(elements, coords, charge, model.unpaired)
    calc.calculator.add("alpb-solvation", "water")
    pos = coords.copy()/BOHR_A

    def objective(x):
        pos[free] = x.reshape(-1, 3)
        energy, gradient = calc.evaluate(pos)
        return energy, gradient[free].ravel()

    initial, _ = objective(pos[free].ravel())
    trial = minimize(objective, pos[free].ravel(), jac=True, method="L-BFGS-B",
                     options={"gtol": TOL, "ftol": 0., "maxiter": 600, "maxls": 40, "maxcor": 15})
    energy, grad = objective(trial.x)
    if not trial.success or abs(grad).max() > TOL or energy > initial:
        raise ValueError(f"environment relaxation failed: {trial.message}, gradient {abs(grad).max()}")
    final = pos*BOHR_A
    return {"state":state, "environment":group, "explicit_water":wet, "inputs_sha256":inputs,
            "method":"GFN2-xTB, spin polarization, ALPB water", "tblite":version("tblite"),
            "formal_charge":charge, "unpaired":model.unpaired, "electrons":sum(Z[x] for x in elements)-charge,
            "labels":labels, "final_xyz_A":final.tolist(), "iterations":trial.nit, "initial_energy_Eh":initial,
            "final_energy_Eh":energy, "max_free_gradient_Eh_per_bohr":float(abs(grad).max()),
            "site_distances_A":model.distances(final[:len(model.labels)])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("state", choices=STATES)
    parser.add_argument("group", choices=("reference","control"))
    parser.add_argument("--water", action="store_true")
    args = parser.parse_args()
    print(json.dumps(calculate(args.state,args.group,args.water), indent=2, allow_nan=False))
