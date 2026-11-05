#!/usr/bin/env python3
"""Make fixed-box GROMACS positions whole and write a diagnostic Amber restart.

The positions must be exported in system atom order from a double-precision
TRR using `gmx_d traj -ox positions.xvg -xvg none -fp`. The GRO file is used
only to verify atom identifiers and box, never as a coordinate source. This
utility supports the orthorhombic POPC reference only, not arbitrary cells.
"""

import argparse
from collections import deque
import hashlib
import json
from pathlib import Path

import numpy as np
import parmed
from parmed.amber import Rst7
from parmed.gromacs import GromacsGroFile


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_gro", type=Path)
    parser.add_argument("frame_gro", type=Path)
    parser.add_argument("positions_xvg", type=Path)
    parser.add_argument("amber_top", type=Path)
    parser.add_argument("amber_reference", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--time-ps", type=float, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(f"refusing to overwrite {args.output}")
    source = GromacsGroFile.parse(str(args.source_gro), skip_bonds=True)
    frame = GromacsGroFile.parse(str(args.frame_gro), skip_bonds=True)
    amber = parmed.load_file(str(args.amber_top))
    restart = Rst7.open(str(args.amber_reference))
    if len(source.atoms) != len(frame.atoms) or len(frame.atoms) != len(amber.atoms):
        raise ValueError("atom counts do not match")
    for index, (a, b, c) in enumerate(zip(source.atoms, frame.atoms, amber.atoms), 1):
        if (a.name, a.residue.name, a.residue.idx) != (b.name, b.residue.name, b.residue.idx):
            raise ValueError(f"source/frame atom identity mismatch at {index}")
        if a.name != c.name:
            raise ValueError(f"source/Amber atom name mismatch at {index}")
    box = np.asarray(restart.box, dtype=float)
    if (not np.allclose(frame.box, box, rtol=0, atol=1e-5)
            or not np.allclose(box[3:], 90, rtol=0, atol=1e-8)
            or np.any(box[:3] <= 0)):
        raise ValueError("only the original fixed orthorhombic box is supported")
    table = np.loadtxt(args.positions_xvg, ndmin=2)
    if table.shape[1] != 1 + 3 * len(amber.atoms) or not np.isfinite(table).all():
        raise ValueError("invalid position table")
    rows = np.flatnonzero(np.isclose(table[:, 0], args.time_ps, rtol=0, atol=1e-9))
    if len(rows) != 1:
        raise ValueError("requested time must identify exactly one position frame")
    raw = table[rows[0], 1:].reshape((-1, 3)) * 10.0  # nm to Å
    graph = [[] for _ in amber.atoms]
    for bond in amber.bonds:
        i, j = bond.atom1.idx, bond.atom2.idx
        graph[i].append(j)
        graph[j].append(i)
    whole = np.full_like(raw, np.nan)
    components = 0
    max_bond = 0.0
    for start in range(len(raw)):
        if np.isfinite(whole[start, 0]):
            continue
        components += 1
        whole[start] = raw[start]
        queue = deque([start])
        while queue:
            i = queue.popleft()
            for j in graph[i]:
                delta = raw[j] - raw[i]
                delta -= box[:3] * np.rint(delta / box[:3])
                distance = float(np.linalg.norm(delta))
                max_bond = max(max_bond, distance)
                if distance > 3.0:
                    raise ValueError(f"bond {i + 1}-{j + 1} is {distance} Å")
                candidate = whole[i] + delta
                if not np.isfinite(whole[j, 0]):
                    whole[j] = candidate
                    queue.append(j)
                elif not np.allclose(whole[j], candidate, rtol=0, atol=1e-6):
                    raise ValueError(f"inconsistent periodic bond cycle at {i + 1}-{j + 1}")
    restart.coordinates = whole
    restart.vels = None
    restart.write(str(args.output))
    written = Rst7.open(str(args.output))
    error = float(np.max(np.abs(np.asarray(written.coordinates).reshape(whole.shape) - whole)))
    if error > 1e-6:
        raise ValueError(f"Amber coordinate round-trip error is {error} Å")
    print(json.dumps({"scope": "whole fixed-box static diagnostic positions",
                      "atoms": len(raw), "time_ps": args.time_ps,
                      "bonded_components": components, "maximum_bond_A": max_bond,
                      "max_coordinate_roundtrip_error_A": error,
                      "max_whole_coordinate_shift_A": float(np.max(np.abs(whole - raw))),
                      "source_gro_sha256": digest(args.source_gro),
                      "frame_gro_sha256": digest(args.frame_gro),
                      "positions_xvg_sha256": digest(args.positions_xvg),
                      "amber_top_sha256": digest(args.amber_top),
                      "amber_reference_sha256": digest(args.amber_reference),
                      "amber_output_sha256": digest(args.output)}, indent=2))


if __name__ == "__main__":
    main()
