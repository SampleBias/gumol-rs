#!/usr/bin/env python3
"""Audit distance-selected SOD3 donors against the recorded hypotheses.

This reproduces the installed MCPB.py step-1 proximity selection of N/O/S/F/
Cl/Br/I atoms, but does not run MCPB, assign bonds or validate coordination.
Distances in the crystal and atom names cannot prove protonation or bonding.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import tomllib

from audit_sod3_metal_conformers import atom


BIND_ATOMS = {"N", "O", "S", "F", "CL", "BR", "I"}
RESIDUES = {"H": "HIS", "D": "ASP"}


def parse_donor(label):
    match = re.fullmatch(r"([HD])(\d+) (\w+)", label)
    if not match:
        raise ValueError(f"invalid donor label: {label}")
    return (int(match[2]), match[3], RESIDUES[match[1]])


def audit_model(path, model, state, cutoff):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != model["sha256"]:
        raise ValueError(f"cluster checksum mismatch: {path}")
    entries = []
    for line in raw.decode("ascii").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            entry = atom(line)
            entry["serial"] = int(line[6:11])
            entries.append(entry)
    if len({a["serial"] for a in entries}) != len(entries):
        raise ValueError("duplicate atom serials")
    donor_graph = {}
    for metal, key in (("CU", "proposed_copper_donors"), ("ZN", "proposed_zinc_donors")):
        metal_atoms = [a for a in entries if a["residue"] == metal and a["name"] == metal]
        if len(metal_atoms) != 1:
            raise ValueError(f"expected one {metal} atom")
        ion = metal_atoms[0]
        requested = [parse_donor(x) for x in state[key]]
        if len(requested) != len(set(requested)):
            raise ValueError("duplicate proposed donor")
        expected = {}
        for resid, name, residue_name in requested:
            matches = [a for a in entries if a["resid"] == resid and a["name"] == name
                       and (a["residue"] == residue_name
                            or (residue_name == "HIS" and a["residue"] == "HIN"))]
            if len(matches) != 1:
                raise ValueError(f"expected one donor for {resid} {name}")
            expected[matches[0]["serial"]] = f"{matches[0]['residue']}{resid}:{name}"
        nearby = []
        for a in entries:
            if a["element"].upper() not in BIND_ATOMS:
                continue
            distance = math.dist(ion["xyz"], a["xyz"])
            nearby.append({"atom_serial": a["serial"], "chain": a["chain"],
                           "residue": a["resid"], "residue_name": a["residue"],
                           "atom": a["name"], "distance_A": distance,
                           "proposed_donor": a["serial"] in expected,
                           "selected_by_cutoff": distance <= cutoff})
        nearby.sort(key=lambda a: a["distance_A"])
        donor_distances = [a["distance_A"] for a in nearby if a["proposed_donor"]]
        others = [a["distance_A"] for a in nearby if not a["proposed_donor"]]
        farthest = max(donor_distances)
        closest_other = min(others)
        donor_graph[metal] = {"ion_atom_serial": ion["serial"],
                              "expected_donors": len(expected),
                              "farthest_expected_donor_A": farthest,
                              "closest_unassigned_binding_atom_A": closest_other,
                              "single_cutoff_interval_A": [farthest, closest_other]
                              if farthest < closest_other else None,
                              "cutoff_selected": [a for a in nearby if a["selected_by_cutoff"]],
                              "missing_expected_at_cutoff": [a for a in nearby
                                                             if a["proposed_donor"] and not a["selected_by_cutoff"]],
                              "unassigned_selected_at_cutoff": [a for a in nearby
                                                                if not a["proposed_donor"] and a["selected_by_cutoff"]]}
    lower = max(m["farthest_expected_donor_A"] for m in donor_graph.values())
    upper = min(m["closest_unassigned_binding_atom_A"] for m in donor_graph.values())
    return {"file": path.name, "sha256": model["sha256"], "state": state["name"],
            "water_present": model["water_A2128"],
            "shared_cutoff_interval_A": [lower, upper] if lower < upper else None,
            "metals": donor_graph}


def audit(cluster_dir, states_path, cutoff=2.8):
    if not math.isfinite(cutoff) or cutoff <= 0:
        raise ValueError("cutoff must be positive and finite")
    manifest = json.loads((cluster_dir / "manifest.json").read_text())
    states = {state["name"]: state for state in tomllib.loads(states_path.read_text())["state"]}
    models = manifest["models"]
    if len(models) != 4:
        raise ValueError("expected four audited starting clusters")
    results = []
    for model in models:
        names = [name for name in states if model["file"].startswith(name + "-")]
        if len(names) != 1:
            raise ValueError(f"ambiguous state for {model['file']}")
        results.append(audit_model(cluster_dir / model["file"], model, states[names[0]], cutoff))
    return {"scope": "Geometry-only MCPB cutoff audit; not a metal force field or bond assignment",
            "states_sha256": hashlib.sha256(states_path.read_bytes()).hexdigest(),
            "cluster_manifest_sha256": hashlib.sha256((cluster_dir / "manifest.json").read_bytes()).hexdigest(),
            "cutoff_A": cutoff, "binding_elements": sorted(BIND_ATOMS),
            "note": "Intervals are geometric only; a shared cutoff must satisfy both metal intervals. "
                    "Water and Asp127 OD2 are unassigned in the recorded hypotheses, not proven non-donors.",
            "models": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cluster_dir", type=Path)
    parser.add_argument("states_toml", type=Path)
    parser.add_argument("--cutoff-A", type=float, default=2.8)
    args = parser.parse_args()
    print(json.dumps(audit(args.cluster_dir, args.states_toml, args.cutoff_A), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
