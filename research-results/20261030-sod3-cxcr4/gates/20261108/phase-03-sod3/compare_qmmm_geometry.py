#!/usr/bin/env python3
"""Compare published SOD3 QM/MM distance shells with the deposited 2JLP sites."""

import argparse
from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess

import audit_sequence_panel as source

PDF_SHA = "6b881f939dd733e17ea4f48ad466d75f338e1de1e0ae3e63e7eb877dbf1ae95f"
CUTOFF = 2.6
STATES = ("oxidized_bridged", "reduced_protonated")
ELEMENTS = {"C", "N", "O", "H", "Cu", "Zn", "S"}


def shell(atoms):
    result = {}
    metals = {}
    for metal in ("Cu", "Zn"):
        centers = [xyz for _, symbol, xyz in atoms if symbol == metal]
        if len(centers) != 1:
            raise ValueError(f"need one {metal} center")
        metals[metal] = centers[0]
        nearest = sorted((math.dist(centers[0], xyz), atom_id, symbol)
                         for atom_id, symbol, xyz in atoms if symbol in {"N", "O", "S"})
        result[metal] = [{"atom": atom_id, "element": symbol, "distance_A": round(dist, 3)}
                         for dist, atom_id, symbol in nearest if dist <= CUTOFF]
    result["Cu_Zn_A"] = round(math.dist(metals["Cu"], metals["Zn"]), 3)
    return result


def coordinates(pdf):
    if sha256(pdf.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError("unexpected supporting-information PDF digest")
    raw = subprocess.check_output(["pdftotext", "-layout", str(pdf.resolve()), "-"], encoding="utf8")
    tables = re.split(r"(?m)^\s*Table S[12]\.\s*$", raw.replace("−", "-"))[1:]
    result = {}
    for i, (state, table) in enumerate(zip(STATES, tables, strict=True)):
        atoms = []
        for line in table.splitlines():
            fields = line.split()
            if not fields or fields[0] not in ELEMENTS:
                continue
            coord = tuple(map(float, fields[1:]))
            if len(coord) != 3 or not all(map(math.isfinite, coord)):
                raise ValueError(f"malformed coordinate row {line}")
            atoms.append((len(atoms) + 1, fields[0], coord))
        formula = Counter(a[1] for a in atoms)
        if formula != {"H": 408+i, "C": 256, "O": 87, "N": 84, "S": 3, "Cu": 1, "Zn": 1}:
            raise ValueError(f"incomplete coordinate table for {state}")
        result[state] = atoms
    return result


def quantum_tables(pdf):
    result = {}
    for i, (state, atoms) in enumerate(coordinates(pdf).items()):
        site = shell(atoms)
        oxygens = [atoms[o["atom"]-1][2] for o in site["Zn"] if o["element"] == "O"]
        if len(oxygens) != 2:
            raise ValueError("unexpected Zn oxygen shell")
        parents = [{"row": row, "C_O_lengths_A": [round(math.dist(xyz, o), 3) for o in oxygens]}
                   for row, elem, xyz in atoms if elem == "C" and all(math.dist(xyz, o) < 1.45 for o in oxygens)]
        site.update(table=f"S{i+1}", atoms=len(atoms), carbon_near_both_Zn_oxygens=parents)
        result[state] = site
    return result


def compare(pdf):
    lines = source.read_pinned("2jlp.pdb").splitlines()
    crystal = {}
    for chain in "ABCD":
        for copper_alt in "AB":
            atoms = []
            for line in lines:
                if not line.startswith(("ATOM  ", "HETATM")) or line[21] != chain:
                    continue
                element = line[76:78].strip().title()
                accepted_alt = copper_alt if element == "Cu" else "A"
                if line[16] not in (" ", accepted_alt):
                    continue
                xyz = tuple(float(line[k:k+8]) for k in (30, 38, 46))
                label = f"{line[17:20].strip()}{int(line[22:26])}.{line[12:16].strip()}"
                atoms.append((label, element, xyz))
            crystal[f"{chain}/Cu-{copper_alt}"] = shell(atoms)
    return {"units": "angstrom", "distance_shell_cutoff_A": CUTOFF,
            "scope": "Heavy N/O/S atoms within a descriptive radius. No bond or oxidation-state assignment.",
            "literature_doi": "10.1021/acs.jpcb.7b03589.s001", "literature_pdf_sha256": PDF_SHA,
            "pdb_sha256": source.PINS["2jlp.pdb"], "qmmm": quantum_tables(pdf), "crystal": crystal}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("supplement_pdf", type=Path)
    print(json.dumps(compare(parser.parse_args().supplement_pdf), indent=2))
