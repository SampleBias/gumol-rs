#!/usr/bin/env python3
"""Measure mixed radial derivatives of the small-cluster energy at fixed geometry."""

import argparse
import json
from pathlib import Path

import numpy as np

from metal_cluster import BOHR_A, read_geometry
from relax_metal_cluster import ElectronicModel


def probe(path):
    c, coords, digest = read_geometry(path)
    p = coords / BOHR_A
    model = ElectronicModel(c.elements, coords, 2, c.unpaired)
    return {"input_sha256": digest, "state": c.state, "water": c.water, "start": c.start,
            **measure(c, coords, p, model)}


def measure(c, coords, p, model):
    h = 0.002  # bohr
    contacts = {}
    for metal in ("225.CU", "226.ZN"):
        m = c.labels.index(metal)
        full_columns = []
        for axis in range(3):
            step = np.zeros_like(p)
            step[m, axis] = h
            _, plus = model.evaluate(p + step)
            _, minus = model.evaluate(p - step)
            full_columns.append((plus-minus)/(2*h))
        columns = np.stack(full_columns, axis=-1)
        for pair, length in c.distances(coords).items():
            source, atom = pair.split("/")
            if source != metal or atom == "226.ZN":
                continue
            i = c.labels.index(atom)
            direction = p[i] - p[m]
            direction /= np.linalg.norm(direction)
            coupling = -float(direction @ columns[i] @ direction)
            step = np.zeros_like(p)
            step[i] = h * direction
            _, plus = model.evaluate(p + step)
            _, minus = model.evaluate(p - step)
            reciprocal = -float(direction @ (plus[m] - minus[m]) / (2*h))
            contacts[pair] = {"distance_A": length, "minus_radial_mixed_derivative_Eh_per_bohr2": coupling,
                              "reciprocal_Eh_per_bohr2": reciprocal, "ligand_row_metal_column_block": columns[i].tolist()}
    # A four-energy mixed difference checks the sign and scale for the second Asp oxygen.
    m, i = (c.labels.index(s) for s in ("226.ZN", "127.OD2"))
    u = p[i] - p[m]
    u /= np.linalg.norm(u)
    h_energy = 0.008
    cross = 0.
    for a in (-1, 1):
        for b in (-1, 1):
            q = p.copy()
            q[m] += a*h_energy*u
            q[i] += b*h_energy*u
            energy, _ = model.evaluate(q)
            cross += a*b*energy
    return {"gradient_difference_step_bohr": h, "energy_difference_step_bohr": h_energy,
            "contacts": contacts, "Zn_OD2_minus_four_energy_mixed_derivative_Eh_per_bohr2": -cross/(4*h_energy**2)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("relaxation", type=Path)
    print(json.dumps(probe(parser.parse_args().relaxation), indent=2, allow_nan=False))
