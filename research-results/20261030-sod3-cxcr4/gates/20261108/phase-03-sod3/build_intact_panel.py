#!/usr/bin/env python3
"""Derive matched protein coordinates from the intact SOD3 reference."""

import argparse
import sys

import numpy as np

from audit_prepared_model import BACKBONE, ONE_TO_THREE, SIDECHAINS, audit_text
from build_common_core import residues, xyz
from build_model_targets import HERE, ROLES, build

CORE = HERE / "working-core.pdb"
PANEL = HERE / "intact-panel"


def check_inventory(pdb, target):
    report = audit_text(pdb, target)
    if report["status"] != "pass" or report["ignored_hetatm_count"]:
        raise ValueError(f"unexpected protein inventory: {report}")


def render(lines, name, provenance=()):
    header = ["REMARK 950 " + name, "REMARK 950 INTACT PROTEIN COORDINATE HYPOTHESIS. MATURE POSITIONS 1-222.",
              "REMARK 950 MODELLED TERMINI. NO EXPLICIT DISULFIDE OR METAL TOPOLOGY."]
    return "\n".join([*header, *provenance, *lines, "END", ""])


def derive(reference, name):
    targets = build()["targets"]
    check_inventory(reference, targets["SOD3_reference"])
    if name == "SOD3_reference":
        return reference
    original = residues(reference)
    target = targets[name]
    substitutions = {s["mature"]: s for s in target["substitutions"]}
    lines = []
    serial = 0
    for line in reference.splitlines():
        if line.startswith("TER"):
            lines.append("TER")
        if not line.startswith("ATOM  "):
            continue
        chain, pos, atom = line[21], int(line[22:26]), line[12:16].strip()
        if pos in substitutions:
            sub = substitutions[pos]
            resname = ONE_TO_THREE[sub["to"]]
            if sub["to"] == "S" and atom == "SG":
                cb = xyz(original[chain][pos]["CB"])
                axis = xyz(line) - cb
                if np.linalg.norm(axis) < 1e-6:
                    raise ValueError("degenerate CB-SG bond")
                oxygen = cb + axis * (1.43 / np.linalg.norm(axis))
                line = (line[:12] + " OG " + line[16:30] + "".join(f"{x:8.3f}" for x in oxygen)
                        + "  1.00  0.00" + line[66:76] + " O")
                atom = "OG"
            if atom not in BACKBONE | set(SIDECHAINS[resname].split()):
                continue
            line = line[:17] + resname + line[20:]
        serial += 1
        lines.append(line[:6] + f"{serial:5d}" + line[11:])
    provenance = [line for line in reference.splitlines() if line.startswith(("REMARK 950 TERMINAL GROWTH", "REMARK 950 CYS219"))]
    out = render(lines, name, provenance)
    check_inventory(out, target)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--construct", choices=list(ROLES), required=True)
    conformations = {"open-74191": PANEL / "SOD3_reference.pdb",
                     "open-74192": PANEL / "alternatives/open-74192.pdb",
                     "AD-BC": PANEL / "alternatives/paired-AD-BC.pdb"}
    parser.add_argument("--conformation", choices=conformations, default="open-74191")
    args = parser.parse_args()
    sys.stdout.write(derive(conformations[args.conformation].read_text(), args.construct))
