#!/usr/bin/env python3
"""Measure the serialized SOD3 models in mature numbering and map matched endpoints."""

import argparse
from collections import defaultdict
import itertools
import json
import math

import numpy as np

from audit_sequence_panel import sha
from build_common_core import peptide_omega, residues, xyz
from build_intact_panel import CORE, PANEL, check_inventory
from build_model_targets import ROLES, build

CHAINS = "ABCD"
# Positions with preserved backbone coordinates on all four intact models.
CORE_POSITIONS = range(39, 203)
BACKBONE_ORDER = ("N", "CA", "C", "O")
SITE = {96: ("ND1",), 98: ("NE2",), 113: ("ND1", "NE2"), 121: ("ND1",),
        124: ("ND1",), 127: ("OD1", "OD2"), 163: ("NE2",)}
CYSTEINES = (45, 107, 189, 190, 195, 219)


def inspect_geometry(pdb, observed):
    chain_atoms = residues(pdb)
    changed = {c: {i for i, atoms in rr.items() if i not in observed[c] or any(
        atoms[a][30:54] != observed[c][i][a][30:54] for a in BACKBONE_ORDER)} for c, rr in chain_atoms.items()}
    sulfur_distances = {}
    links, bad_peptides, inverted, twists = {}, [], [], []
    grid = defaultdict(list)
    short_contacts = []
    for chain, rr in chain_atoms.items():
        links[chain] = {f"{p}-{q}": round(math.dist(xyz(rr[p]["SG"]), xyz(rr[q]["SG"])), 3)
                        for p, q in [(45, 190), (107, 189)]}
        for i, atoms in rr.items():
            points = {a: xyz(line) for a, line in atoms.items()}
            if "CB" in points:
                n, c, b = [points[a] - points["CA"] for a in ["N", "C", "CB"]]
                if np.dot(n, np.cross(c, b)) <= 0:
                    inverted.append(f"{chain}/{i}")
            if i > 1:
                previous = rr[i - 1]
                c = xyz(previous["C"])
                length = math.dist(c, points["N"])
                if not 1.15 < length < 1.8:
                    bad_peptides.append([chain, i - 1, i, round(length, 3)])
                omega = math.degrees(peptide_omega(xyz(previous["CA"]), c, points["N"], points["CA"]))
                if abs(omega) < 150 and (i in changed[chain] or i - 1 in changed[chain]):
                    twists.append([chain, i - 1, i, round(omega, 2)])
            for name, point in points.items():
                cell = tuple(math.floor(v / 2.0) for v in point)
                for delta in itertools.product((-1, 0, 1), repeat=3):
                    key = tuple(a+b for a, b in zip(cell, delta))
                    for other_chain, j, other_name, other_point in grid.get(key, ()):
                        if other_chain == chain and (i == j or
                                (j == i - 1 and other_name == "C" and name == "N")):
                            continue
                        dist = math.dist(point, other_point)
                        if dist < 2.0:
                            short_contacts.append({"pair": [f"{other_chain}/{j}/{other_name}", f"{chain}/{i}/{name}"],
                                                   "A": round(dist, 3),
                                                   "involves_terminal_build": j in changed[other_chain] or i in changed[chain]})
                grid[cell].append((chain, i, name, point))
    for a, b in itertools.combinations(CHAINS, 2):
        sulfur_distances[a+b] = round(math.dist(xyz(chain_atoms[a][219]["SG"]), xyz(chain_atoms[b][219]["SG"])), 3)
    return {"Cys219_SG_pair_distances_A": sulfur_distances, "intrachain_SG_pair_distances_A": links,
            "peptide_CN_outside_1.15_to_1.80_A": bad_peptides, "nonpositive_CA_chiral_volumes": inverted,
            "new_peptide_abs_omega_below_150_deg": twists,
            "interresidue_pairs_below_2_A_except_peptide_CN": sorted(short_contacts, key=lambda item: item["A"])}


def selections(models):
    header = ["selection", "chain", "mature", "precursor", "atom", *models]
    rows = []
    for chain in CHAINS:
        keys = [("core_backbone", i, a) for i in CORE_POSITIONS for a in BACKBONE_ORDER]
        keys += [("metal_site", i, a) for i, names in SITE.items() for a in names]
        keys += [("cysteine_site", i, "OG" if i == 195 else "SG") for i in CYSTEINES]
        keys += [("Asn89_glycosylation_site", 89, "ND2")]
        keys += [("panel_position", i, "CA") for i in (180, 186, 195, 213, 219)]
        for selection, i, atom in keys:
            ids = []
            for name, chains in models.items():
                actual = "SG" if selection == "cysteine_site" and i == 195 and name != "SOD3_C195S_mature" else atom
                ids.append(chains[chain][i][actual][6:11].strip())
            label = "SG/OG_by_construct" if selection == "cysteine_site" and i == 195 else atom
            rows.append([selection, chain, str(i), str(i + 18), label, *ids])
    return "\n".join("\t".join(row) for row in (header, *rows)) + "\n"


def panel_report():
    observed = residues(CORE.read_text())
    targets = build()["targets"]
    base = residues((PANEL / "SOD3_reference.pdb").read_text())
    changed_core = {ch: {i: [a for a, line in atoms.items() if line[30:54] != base[ch][i][a][30:54]]
                         for i, atoms in rr.items() if any(line[30:54] != base[ch][i][a][30:54] for a, line in atoms.items())}
                    for ch, rr in observed.items()}
    reports = {}
    for name, target in targets.items():
        data = (PANEL / f"{name}.pdb").read_bytes()
        pdb = data.decode("ascii")
        check_inventory(pdb, target)
        geometry = inspect_geometry(pdb, observed)
        reports[name] = {"sha256": sha(data), "role": target["role"], "substitutions": target["substitutions"],
                         "sequence_and_heavy_atom_inventory": "pass", "residues_per_chain": 222,
                         "protein_atoms": sum(line.startswith("ATOM  ") for line in pdb.splitlines()),
                         **geometry}
    return {"units": "angstrom and degrees", "common_backbone_selection": "A/B/C/D mature 39-202, N CA C O",
            "reference_repositioned_core_atoms": changed_core,
            "positions_added_to_partial_template": {c: [i for i in range(1, 223) if i not in rr] for c, rr in observed.items()},
            "core_source_sha256": sha(CORE.read_bytes()), "models": reports}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selections", action="store_true")
    if parser.parse_args().selections:
        models = {name: residues((PANEL / f"{name}.pdb").read_text()) for name in ROLES}
        print(selections(models), end="")
    else:
        print(json.dumps(panel_report(), indent=2))
