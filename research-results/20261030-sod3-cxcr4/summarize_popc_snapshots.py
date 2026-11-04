#!/usr/bin/env python3
"""Compare saved energy/force snapshots against the OpenMM 1e-7 snapshot."""

import argparse
import json
from pathlib import Path

import numpy as np


def read_snapshot(path):
    with path.open(encoding="utf8") as handle:
        header = handle.readline().split()
    if len(header) != 2 or header[0] != "energy_kj_mol":
        raise ValueError(f"invalid snapshot header: {path}")
    return float(header[1]), np.loadtxt(path, skiprows=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    ref_energy, ref_forces = read_snapshot(args.directory / "openmm-1e-7.txt")
    files = [
        "gumol-snapshot.txt", "gumol-ewald.txt", "gumol-pme-tight.txt",
        "gumol-pme-spacing-0.75.txt", "gumol-pme-spacing-0.5.txt",
        "gumol-pme-1e-9-spacing-0.5.txt", "gumol-pme-1e-9-spacing-0.35.txt",
        "gumol-pme-1e-9-spacing-0.25.txt",
        "gumol-ewald-tight.txt", "gumol-ewald-1e-9.txt", "gumol-ewald-1e-11.txt",
        "openmm-1e-6.txt", "openmm-1e-8.txt",
    ]
    results = {}
    for name in files:
        path = args.directory / name
        if not path.is_file() or path.stat().st_size == 0:
            continue
        energy, forces = read_snapshot(path)
        if forces.shape != ref_forces.shape:
            raise ValueError(f"force dimensions do not match: {path}")
        delta = forces - ref_forces
        results[name] = {
            "energy_kj_mol": energy,
            "energy_difference_kj_mol": energy - ref_energy,
            "force_component_rms_difference_kj_mol_nm": float(np.sqrt(np.mean(delta * delta))),
            "max_atom_force_difference_kj_mol_nm": float(np.max(np.linalg.norm(delta, axis=1))),
        }
    print(json.dumps({"reference": "openmm-1e-7.txt", "reference_energy_kj_mol": ref_energy,
                      "atoms": len(ref_forces), "comparisons": results}, indent=2))


if __name__ == "__main__":
    main()
