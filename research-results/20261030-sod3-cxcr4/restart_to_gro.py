#!/usr/bin/env python3
"""Write a high-precision GRO frame for a GROMACS static rerun."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import parmed
from openmm import app, unit
from parmed.gromacs import GromacsGroFile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("amber_top", type=Path)
    parser.add_argument("amber_crd", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(f"refusing to overwrite {args.output}")
    structure = parmed.load_file(str(args.amber_top), xyz=str(args.amber_crd))
    GromacsGroFile.write(structure, str(args.output), precision=9, combine="all")
    original = app.AmberInpcrdFile(str(args.amber_crd))
    # OpenMM's GRO reader assumes three coordinate decimals; use ParmEd's
    # variable-width reader for this nine-decimal diagnostic file.
    result = GromacsGroFile.parse(str(args.output), skip_bonds=True)
    first = np.asarray(original.positions.value_in_unit(unit.nanometer))
    second = np.asarray(result.coordinates) / 10.0  # ParmEd stores Å.
    if first.shape != second.shape:
        raise ValueError("atom counts differ")
    max_difference = float(np.max(np.abs(first - second)))
    if max_difference > 1e-9:
        raise ValueError(f"coordinate difference exceeds 1e-9 nm: {max_difference}")
    print(json.dumps({"atoms": len(first), "max_coordinate_difference_nm": max_difference,
                      "input_sha256": hashlib.sha256(args.amber_crd.read_bytes()).hexdigest(),
                      "output_sha256": hashlib.sha256(args.output.read_bytes()).hexdigest()}, indent=2))


if __name__ == "__main__":
    main()
