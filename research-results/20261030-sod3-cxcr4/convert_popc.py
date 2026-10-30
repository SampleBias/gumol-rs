#!/usr/bin/env python3
"""Create diagnostic Amber files from the published GROMACS POPC input.

Run in an environment with ParmEd. Output is diagnostic and must not be used
for production without independent force, constraint, and ensemble checks.
"""

import argparse
from pathlib import Path

import parmed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("topology")
    parser.add_argument("coordinates")
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    structure = parmed.load_file(args.topology, xyz=args.coordinates)
    raw = args.output_dir / "popc-raw.prmtop"
    structure.save(str(raw), overwrite=True)
    structure.save(str(args.output_dir / "popc.inpcrd"), overwrite=True)
    amber = parmed.load_file(str(raw))
    normalized = 0
    for torsion in amber.dihedral_types:
        if torsion.per == 0:
            if torsion.phi_k != 0:
                raise ValueError("cannot normalize a zero-periodicity torsion with nonzero amplitude")
            torsion.per = 1
            normalized += 1
    amber.save(str(args.output_dir / "popc-normalized.prmtop"), overwrite=True)
    print(f"Normalized {normalized} zero-amplitude torsion parameter entries.")


if __name__ == "__main__":
    main()
