#!/usr/bin/env python3
"""Translate existing matched SOD3 endpoints into 1-based Amber atom indices."""

import argparse
import csv
import sys
from pathlib import Path

from audit_sequence_panel import sha
from build_model_targets import ROLES
from build_intact_panel import PANEL
import json


def write(panel, output):
    indices = {}
    for name in ROLES:
        directory = panel/name
        data = directory/"solute-atoms.tsv"
        m = json.loads((directory/"build.json").read_bytes())
        if sha(data.read_bytes())!=m["files_sha256"][data.name]:
            raise ValueError(f"changed atom map for {name}")
        with data.open() as f:
            rows = list(csv.DictReader(f,delimiter="\t"))
        indices[name] = {(r["chain"],r["mature_or_hetero"],r["atom"]):int(r["amber_index"]) for r in rows}
        if len(indices[name])!=len(rows):
            raise ValueError("ambiguous atom labels")
    writer = csv.writer(output,delimiter="\t",lineterminator="\n")
    writer.writerow(["selection","chain","mature_or_hetero","precursor","atom",*ROLES])
    with (PANEL/"atom-selections.tsv").open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            values = []
            for name in ROLES:
                atom = row["atom"]
                if atom=="SG/OG_by_construct":
                    atom = "OG" if name=="SOD3_C195S_mature" else "SG"
                values.append(indices[name][row["chain"],row["mature"],atom])
            writer.writerow([row[k] for k in ("selection","chain","mature","precursor","atom")]+values)
    for chain in "ABCD":
        for number, atom in (("225", "CU"), ("226", "ZN")):
            writer.writerow(["metal_ion", chain, number, "", atom,
                             *(indices[name][chain,number,atom] for name in ROLES)])


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("packages",type=Path)
    write(p.parse_args().packages,sys.stdout)
