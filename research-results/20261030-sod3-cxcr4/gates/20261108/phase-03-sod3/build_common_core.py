#!/usr/bin/env python3
"""Build a partial SOD3 reference, retaining sterically screened chain-D grafts."""

import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np

import audit_prepared_model
import audit_sequence_panel as source
import build_model_targets
import build_reference_core
import verify_reference_core

SPAN = range(37, 206)


def residues(pdb):
    chains = {chain: {} for chain in "ABCD"}
    for line in pdb.splitlines():
        if line.startswith("ATOM  "):
            atoms = chains[line[21]].setdefault(int(line[22:26]), {})
            name = line[12:16].strip()
            if name in atoms:
                raise ValueError(f"duplicate atom: {line}")
            atoms[name] = line
    return chains


def xyz(line):
    return np.array([float(line[i:i + 8]) for i in (30, 38, 46)])


def backbone_frame(atoms, names):
    first, origin, last = (xyz(atoms[name]) for name in names)
    axis = first - origin
    normal = np.cross(axis, last - origin)
    if min(np.linalg.norm(axis), np.linalg.norm(normal)) < 1e-6:
        raise ValueError("degenerate junction backbone")
    axis /= np.linalg.norm(axis)
    normal /= np.linalg.norm(normal)
    return origin, np.column_stack((axis, np.cross(normal, axis), normal))


def peptide_omega(ca_left, carbon, nitrogen, ca_right):
    axis = nitrogen - carbon
    left = np.cross(carbon - ca_left, axis)
    right = np.cross(axis, ca_right - nitrogen)
    if min(np.linalg.norm(left), np.linalg.norm(right)) < 1e-6:
        raise ValueError("degenerate peptide plane")
    return math.atan2(np.dot(left, ca_right - nitrogen) * np.linalg.norm(axis), np.dot(left, right))


def align_fragment(donor, positions, anchor, original):
    upstream = positions[-1] < anchor
    names = ("CA", "N", "C") if upstream else ("CA", "C", "O")
    origin, donor_axes = backbone_frame(donor[anchor], names)
    destination, target_axes = backbone_frame(original[anchor], names)
    rotation = target_axes @ donor_axes.T

    def place(point):
        return destination + rotation @ (point - origin)

    if upstream:
        ca_left, carbon = (place(xyz(donor[positions[-1]][k])) for k in ("CA", "C"))
        nitrogen, ca_right = (xyz(original[anchor][k]) for k in ("N", "CA"))
    else:
        ca_left, carbon = (xyz(original[anchor][k]) for k in ("CA", "C"))
        nitrogen, ca_right = (place(xyz(donor[positions[0]][k])) for k in ("N", "CA"))
    omega = peptide_omega(ca_left, carbon, nitrogen, ca_right)
    angle = (math.pi - omega) * (-1 if upstream else 1)
    axis = nitrogen - carbon
    axis /= np.linalg.norm(axis)

    # Rotate only the donor fragment about the joining C–N bond to model a trans peptide.
    def transfer(point):
        delta = place(point) - carbon
        return (carbon + delta * math.cos(angle) + np.cross(axis, delta) * math.sin(angle)
                + axis * np.dot(axis, delta) * (1 - math.cos(angle)))

    return transfer, round(math.degrees(omega), 3)


def extend(chain, original, donor):
    start, end = min(original), max(original)
    if set(original) != set(range(start, end + 1)) or not set(original) <= set(SPAN):
        raise ValueError("expected a contiguous deposited core within 37–205")
    extended, added, raw_omega = original.copy(), {}, {}
    for positions, anchor in [(range(SPAN.start, start), start), (range(end + 1, SPAN.stop), end)]:
        if not positions:
            continue
        transfer, raw_omega[anchor] = align_fragment(donor, positions, anchor, original)
        for pos in positions:
            records = {}
            for name, line in donor[pos].items():
                point = transfer(xyz(line))
                coords = "".join(f"{value:8.3f}" for value in point)
                # Occupancy and B on transferred atoms are placeholders, not measurements.
                records[name] = line[:21] + chain + line[22:30] + coords + "  1.00  0.00" + line[66:]
            extended[pos] = records
            added[pos] = anchor
    return extended, added, raw_omega


def graft_diagnostics(chains, added, pdb):
    atoms = {(chain, pos, name): xyz(line)
             for chain, group in chains.items() for pos, records in group.items()
             for name, line in records.items()}
    keys = list(atoms)
    coords = np.array(list(atoms.values()))
    hetero = [line for line in pdb.splitlines() if line.startswith("HETATM")]
    hetero_xyz = np.array([xyz(line) for line in hetero])
    overlaps, hetero_contacts, joins = [], [], []
    for i, key in enumerate(keys):
        chain, pos, name = key
        if pos not in added[chain]:
            continue
        for h in np.flatnonzero(np.linalg.norm(hetero_xyz - coords[i], axis=1) < 2.0):
            hetero_contacts.append({"atom": key, "source_hetatm_serial": int(hetero[h][6:11]),
                                   "residue": hetero[h][17:27].strip(),
                                   "angstrom": round(math.dist(coords[i], hetero_xyz[h]), 4)})
        for j in np.flatnonzero(np.linalg.norm(coords - coords[i], axis=1) < 2.0):
            other = keys[j]
            oc, op, on = other
            if oc == chain and op == pos:
                continue
            if op in added[oc] and j <= i:
                continue
            if oc == chain and ((op - pos, name, on) in ((1, "C", "N"), (-1, "N", "C"))):
                continue
            overlaps.append({"atoms": [key, other], "angstrom": round(math.dist(coords[i], coords[j]), 4)})
    for chain in chains:
        for left, right in itertools.pairwise(sorted(chains[chain])):
            if (left in added[chain]) != (right in added[chain]):
                distance = math.dist(atoms[chain, left, "C"], atoms[chain, right, "N"])
                omega = peptide_omega(atoms[chain, left, "CA"], atoms[chain, left, "C"],
                                      atoms[chain, right, "N"], atoms[chain, right, "CA"])
                joins.append({"chain": chain, "positions": [left, right], "C_N_angstrom": round(distance, 4),
                              "omega_degrees": round(math.degrees(omega), 3)})
    return joins, overlaps, hetero_contacts


def build():
    pdb = source.read_pinned("2jlp.pdb")
    core = build_reference_core.build(pdb)
    verify_reference_core.verify(pdb, core)
    original = residues(core)
    donor = original["D"]
    if set(donor) != set(SPAN):
        raise ValueError("chain D must cover exactly 37–205")
    chains, added, raw_omega = {}, {}, {}
    for chain, observed in original.items():
        chains[chain], added[chain], raw_omega[chain] = extend(chain, observed, donor)
    joins, overlaps, hetero_contacts = graft_diagnostics(chains, added, pdb)
    rejected = set()
    for contact in hetero_contacts:
        chain, pos, _ = contact["atom"]
        rejected.add((chain, added[chain][pos]))
    for pair in overlaps:
        for chain, pos, _ in pair["atoms"]:
            if pos in added[chain]:
                rejected.add((chain, added[chain][pos]))
    for join in joins:
        chain = join["chain"]
        anchor = next(p for p in join["positions"] if p not in added[chain])
        join["omega_before_trans_adjustment_degrees"] = raw_omega[chain][anchor]
        if not 1.15 < join["C_N_angstrom"] < 1.8 or abs(join["omega_degrees"]) < 179.9:
            rejected.add((chain, anchor))

    lines = [
        "REMARK 950 PARTIAL SOD3 PROTEIN CORE. MODELED ADDITIONS LISTED BELOW.",
        "REMARK 950 ASYMMETRIC UNIT 2JLP. CANONICAL ALA40. ALT BLANK OR A.",
        "REMARK 950 TRANSFERRED ATOMS USE PLACEHOLDER OCCUPANCY 1 AND B 0.",
        "REMARK 950 TERMINI INCOMPLETE. NO HETEROATOMS OR TOPOLOGY.",
    ]
    trials = []
    for chain, mapping in added.items():
        for pos, anchor in mapping.items():
            keep = (chain, anchor) not in rejected
            trials.append({"chain": chain, "position": pos, "donor": "D", "anchor": anchor, "retained": keep})
            if keep:
                lines.append(f"REMARK 950 MODELED {chain} {pos} FROM D {pos} USING ANCHOR {anchor}")
            else:
                del chains[chain][pos]

    serial = 0
    for group in chains.values():
        for _, atoms in sorted(group.items()):
            for line in atoms.values():
                serial += 1
                lines.append(f"ATOM  {serial:5d}" + line[11:].rstrip())
        serial += 1
        last = group[max(group)]["CA"]
        lines.append(f"TER   {serial:5d}      " + last[17:27].rstrip())
    result = "\n".join(lines + ["END", ""])
    reference = build_model_targets.build()["targets"]["SOD3_reference"]
    inventory = audit_prepared_model.audit_text(result, reference)
    sequence = reference["candidate_mature_sequence"]
    coverage = {}
    for chain, group in chains.items():
        record = inventory["chains"][chain]
        missing = sorted(set(range(1, len(sequence) + 1)) - set(group))
        if (inventory["errors"] or record["missing_positions"] != missing
                or record["sequence_mismatches"] or record["atom_inventory_issues"]):
            raise ValueError(f"unexpected sequence, coordinates or atom inventory in {chain}")
        coverage[chain] = [min(group), max(group)]
    report = {
        "scope": "Partial protein core in the published asymmetric-unit placement",
        "source_pdb_sha256": source.PINS["2jlp.pdb"],
        "canonical_core_sha256": source.sha(core.encode("ascii")),
        "model_sha256": source.sha(result.encode("ascii")),
        "script_sha256": source.sha(Path(__file__).read_bytes()),
        "intact_target_sequence_sha256": reference["candidate_mature_sequence_sha256"],
        "mature_span_inclusive_by_chain": coverage, "precursor_offset": 18,
        "graft_trials": trials, "trial_junctions": joins, "trial_pairs_below_2A": overlaps,
        "trial_hetero_contacts_below_2A": hetero_contacts,
        "modeled_atom_count": sum(len(chains[g["chain"]][g["position"]]) for g in trials if g["retained"]),
        "total_atom_count": serial - len(chains), "full_target_sequence_check": inventory["status"],
    }
    return result, report


def build_alignment(model, processed=False):
    chains = residues(model)
    targets = build_model_targets.build()["targets"]
    reference = targets["SOD3_reference"]["candidate_mature_sequence"]
    masks = []
    for group in chains.values():
        masks.append("".join(source.AA[group[pos]["CA"][17:20]] if pos in group else "-"
                             for pos in range(1, len(reference) + 1)))
    lines = [">P1;working-core", f"structureM:working-core:{min(chains['A'])}:A:{max(chains['D'])}:D::::",
             "/\n".join(masks) + "*"]
    if processed:
        endpoints = {"SOD3_reference": (209, "E"), "SOD3_R213G_mature": (213, "G")}
    else:
        endpoints = {name: (222, "A") for name in targets}
    for name, (end, last) in endpoints.items():
        target = targets[name]
        sequence = target["candidate_mature_sequence"]
        if sequence[0] != "W" or sequence[end - 1] != last:
            raise ValueError(f"terminal identity mismatch for {name}")
        code = f"{name}_through_{last}{end}" if processed else name
        aligned = sequence[:end].ljust(len(reference), "-")
        lines.extend([f">P1;{code}", f"sequence:{code}:1:A:{end}:D::::",
                      "/\n".join(aligned for _ in target["chain_ids"]) + "*"])
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--report", action="store_true", help="emit provenance and trial geometry as JSON")
    output.add_argument("--alignment", action="store_true", help="emit the intake alignment for all intact targets")
    output.add_argument("--processed-alignment", action="store_true", help="emit the two processed alternatives")
    args = parser.parse_args()
    model, report = build()
    if args.report:
        print(json.dumps(report, indent=2))
    elif args.alignment or args.processed_alignment:
        print(build_alignment(model, args.processed_alignment), end="")
    else:
        print(model, end="")
