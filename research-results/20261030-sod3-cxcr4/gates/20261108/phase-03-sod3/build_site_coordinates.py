#!/usr/bin/env python3
"""Place individual deposited Cu/Zn conformers on the fixed-core intact panel."""

import argparse
import json
import math

from audit_sequence_panel import read_pinned, sha
from build_common_core import residues, xyz
from build_intact_panel import CORE, PANEL
from build_model_targets import ROLES


def deposited_sites():
    lines = [s for s in read_pinned("2jlp.pdb").splitlines() if s.startswith("HETATM")]
    sites = {}
    for chain in "ABCD":
        local = [s for s in lines if s[21] == chain]
        metals = {key: next(s for s in local if s[76:78].strip() == element and s[16] == alt)
                  for key, element, alt in [("Cu-A", "CU", "A"), ("Cu-B", "CU", "B"), ("Zn", "ZN", " ")]}
        # Use the same water set when comparing copper alternates.
        waters = [s for s in local if s[17:20] == "HOH" and s[16] in " A"
                  and min(math.dist(xyz(s), xyz(m)) for m in metals.values()) <= 3.5]
        sites[chain] = metals, waters
    return sites


def check_frame(chains):
    for chain, rr in residues(CORE.read_text()).items():
        for i in range(39, 203):
            atoms = rr[i]
            for name in ("N", "CA", "C", "O"):
                if chains[chain][i][name][30:54] != atoms[name][30:54]:
                    raise ValueError("protein no longer in fixed crystal-core frame")


def place(pdb, copper, water, *, glycosylated=False):
    chains = residues(pdb)
    check_frame(chains)
    lines = [s for s in pdb.splitlines() if s != "END"]
    if glycosylated:
        heteroatoms = [s for s in lines if s.startswith("HETATM")]
        if {s[21] for s in heteroatoms} != set("EFGH") or any(
                s[17:20] not in {"NAG","BMA","MAN","FUC","GAL","SIA"} for s in heteroatoms):
            raise ValueError("expected only the four Asn89 glycans in the starting heteroatoms")
    elif any(s.startswith(("HETATM", "CONECT")) for s in lines):
        raise ValueError("input already contains heteroatoms or bonds")
    lines.insert(1, f"REMARK 950 2JLP CU ALT {copper}, ZN. NEAR-SITE WATER OXYGENS: {water.upper()}.")
    serial = max(int(s[6:11]) for s in lines if s.startswith(("ATOM  ","HETATM")))
    added = []
    for metals, waters in deposited_sites().values():
        for line in [metals["Cu-" + copper], metals["Zn"], *(waters if water == "include" else [])]:
            serial += 1
            # Keep deposited occupancies. A single selected conformer has a blank altLoc.
            added.append(line[:6] + f"{serial:5d}" + line[11:16] + " " + line[17:].rstrip())
    before_bonds = next((i for i,s in enumerate(lines) if s.startswith("CONECT")),len(lines))
    lines[before_bonds:before_bonds] = added
    return "\n".join([*lines, "END", ""])


def local_report():
    sites = deposited_sites()
    out = {}
    for name in ROLES:
        data = (PANEL / f"{name}.pdb").read_bytes()
        chains = residues(data.decode("ascii"))
        check_frame(chains)
        report = {}
        for chain, (metals, waters) in sites.items():
            entries = {}
            for key, metal in metals.items():
                center = xyz(metal)
                nearest = {}
                for i in (89, 180, 186, 195, 213, 219):
                    distances = [(math.dist(xyz(s), center), atom) for atom, s in chains[chain][i].items()]
                    distance, atom = min(distances)
                    nearest[str(i)] = [atom, round(distance, 3)]
                entries[key] = {"deposited_serial": int(metal[6:11]), "occupancy": float(metal[54:60]),
                                "nearest_residue_atom_A": nearest,
                                "water_distances_A": {str(int(s[22:26])): round(math.dist(xyz(s), center), 3) for s in waters}}
            report[chain] = entries
        out[name] = {"input_sha256": sha(data), "sites": report}
    return {"units": "angstrom", "scope": "Unrelaxed protein and deposited sites in the fixed-core frame.",
            "constructs": out}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("report")
    coords = sub.add_parser("pdb")
    coords.add_argument("construct", choices=ROLES)
    coords.add_argument("--copper-alt", choices="AB", required=True)
    coords.add_argument("--water", choices=["include", "omit"], required=True)
    coords.add_argument("--glycosylated",action="store_true",help="include the 12-sugar Asn89 alternative on each subunit")
    args = parser.parse_args()
    if args.command == "pdb":
        if args.glycosylated:
            from build_asn89_glycan import build
            protein, _ = build(args.construct)
        else:
            protein = (PANEL / f"{args.construct}.pdb").read_text()
        print(place(protein,args.copper_alt,args.water,glycosylated=args.glycosylated),end="")
    else:
        print(json.dumps(local_report(), indent=2))
