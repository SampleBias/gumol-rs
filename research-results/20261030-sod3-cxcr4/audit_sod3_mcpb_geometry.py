#!/usr/bin/env python3
"""Audit reduced MCPB probe geometry and atom mapping, not chemical validity.

The input is the previously generated step-1 directory. This verifies checksums
and compares each unreviewed Gaussian coordinate against MCPB's PDB model in
order. It does not validate the chosen quantum method, protonation, bond orders,
spin state, donor chemistry, or charge/force-field parameters.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pdb_atoms(path):
    records = []
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            residue, name = line[17:20].strip(), line[12:16].strip()
            # MCPB's output PDB lacks element columns. In this protein probe,
            # CA/CH3 are carbon atom names; only residue CU or ZN is a metal.
            element = {"CU": "Cu", "ZN": "Zn"}.get(residue, name[:1].upper())
            if element not in {"H", "C", "N", "O", "S", "Cu", "Zn"}:
                raise ValueError(f"unrecognized probe element: {residue} {name}")
            records.append({"serial": int(line[6:11]), "residue": int(line[22:26]),
                            "residue_name": residue, "atom": name, "element": element,
                            "xyz_A": [float(line[i:i+8]) for i in (30, 38, 46)]})
    if not records or len({a["serial"] for a in records}) != len(records):
        raise ValueError(f"empty PDB or duplicate serials: {path}")
    return records


def qm_atoms(path):
    lines = path.read_text().splitlines()
    marks = [i for i, line in enumerate(lines) if re.fullmatch(r"\s*[+-]?\d+\s+\d+\s*", line)]
    if len(marks) != 1:
        raise ValueError(f"cannot uniquely locate charge and multiplicity in {path}")
    charge, multiplicity = map(int, lines[marks[0]].split())
    atoms = []
    for line in lines[marks[0]+1:]:
        fields = line.split()
        if not fields:
            break
        if len(fields) != 4:
            raise ValueError(f"unexpected QM coordinate line in {path}")
        xyz = [float(v) for v in fields[1:]]
        if not all(math.isfinite(v) for v in xyz):
            raise ValueError("nonfinite QM coordinate")
        atoms.append((fields[0].capitalize(), xyz))
    return charge, multiplicity, atoms


def audit(directory):
    summary_path = directory / "summary.json"
    summary = json.loads(summary_path.read_text())
    for name, expected in summary["artifact_sha256"].items():
        if Path(name).name != name or digest(directory / name) != expected:
            raise ValueError(f"artifact checksum mismatch: {name}")
    result = []
    for model, pdb_name, inputs in (
        ("small", "REDUCED_PROBE_small.pdb", ["REDUCED_PROBE_small_opt.com.UNREVIEWED"]),
        ("large", "REDUCED_PROBE_large.pdb", ["REDUCED_PROBE_large_mk.com.UNREVIEWED"]),
    ):
        atoms = pdb_atoms(directory / pdb_name)
        checks = []
        for name in inputs:
            charge, multiplicity, coords = qm_atoms(directory / name)
            if (charge, multiplicity) != (2, 1) or len(coords) != len(atoms):
                raise ValueError(f"unexpected charge, spin or atom count: {name}")
            if any(a["element"] != q[0] for a, q in zip(atoms, coords)):
                raise ValueError(f"PDB/QM element or atom order mismatch: {name}")
            max_distance = max(math.dist(a["xyz_A"], q[1]) for a, q in zip(atoms, coords))
            if max_distance > 0.001:
                raise ValueError(f"PDB/QM coordinates differ: {name}")
            checks.append({"file": name, "max_PDB_QM_coordinate_difference_A": max_distance})
        record = {"model": model, "pdb": pdb_name, "atoms": len(atoms), "qm_input_checks": checks}
        if model == "small":
            opt = (directory / inputs[0]).read_text()
            fc_name = "REDUCED_PROBE_small_fc.com.UNREVIEWED"
            fc = (directory / fc_name).read_text()
            opt_checkpoint = re.search(r"(?im)^%chk\s*=\s*(\S+)\s*$", opt)
            fc_checkpoint = re.search(r"(?im)^%chk\s*=\s*(\S+)\s*$", fc)
            if (not opt_checkpoint or not fc_checkpoint or opt_checkpoint[1] != fc_checkpoint[1]
                    or "geom=allcheckpoint" not in fc.lower() or "guess=read" not in fc.lower()):
                raise ValueError("force-constant input does not reference the optimization checkpoint")
            record["force_constant_input"] = {"file": fc_name, "checkpoint": opt_checkpoint[1],
                                               "scope": "reads geometry from future optimization checkpoint; no coordinates to compare"}
            pairs = [(math.dist(a["xyz_A"], b["xyz_A"]), a, b)
                     for i, a in enumerate(atoms) for b in atoms[i+1:] if a["residue"] != b["residue"]]
            distance, first, second = min(pairs, key=lambda item: item[0])
            if distance < 1.2:
                raise ValueError("gross inter-fragment overlap in small model")
            record["closest_distinct_residue_pair"] = {
                "distance_A": distance,
                "atoms": [{k: a[k] for k in ("serial", "residue", "residue_name", "atom")}
                          for a in (first, second)]}
        result.append(record)
    return {"scope": "MCPB probe checksum and geometry mapping only; not QM or force-field validation",
            "source_summary_sha256": digest(summary_path), "models": result,
            "limitations": "No assessment of bond orders, chemical state, full sterics, QM method or parameters."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.directory), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
