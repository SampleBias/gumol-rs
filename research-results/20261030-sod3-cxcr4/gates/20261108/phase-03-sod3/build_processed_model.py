#!/usr/bin/env python3
"""Build the two prespecified homogeneous terminal-processing alternatives."""

import argparse
import math
import sys

import numpy as np

from audit_prepared_model import BACKBONE, ONE_TO_THREE, SIDECHAINS
from build_common_core import residues, xyz
from build_intact_panel import PANEL, check_inventory
from build_model_targets import build

ENDPOINTS = {"SOD3_reference": (209, "E"), "SOD3_R213G_mature": (213, "G")}


def trim(pdb, name):
    target = build()["targets"][name]
    check_inventory(pdb, target)
    end, last = ENDPOINTS[name]
    sequence = target["candidate_mature_sequence"][:end]
    if sequence[-1] != last:
        raise ValueError("unexpected processed endpoint")
    chains = residues(pdb)
    lines = [f"REMARK 950 {name} PROCESSED THROUGH {last}{end}.",
             "REMARK 950 HOMOGENEOUS TRUNCATION OF OPEN INTACT PANEL. MODELLED OXT."]
    serial = 0
    for chain, rr in chains.items():
        for i in range(1, end+1):
            for line in rr[i].values():
                serial += 1
                lines.append(line[:6] + f"{serial:5d}" + line[11:])
        # Put the new oxygen on the opposite side of the CA-C axis in the carbonyl plane.
        atoms = rr[end]
        ca, c, o = (xyz(atoms[a]) for a in ("CA", "C", "O"))
        unit = (ca-c) / np.linalg.norm(ca-c)
        perpendicular = o-c - np.dot(o-c, unit)*unit
        perpendicular /= np.linalg.norm(perpendicular)
        angle = math.radians(117.)
        point = c + 1.25*(math.cos(angle)*unit - math.sin(angle)*perpendicular)
        serial += 1
        lines.append(f"ATOM  {serial:5d}  OXT" + atoms["O"][16:30] + "".join(f"{x:8.3f}" for x in point)
                     + "  1.00  0.00           O")
        lines.append("TER")
    output = "\n".join([*lines, "END", ""])
    for chain, rr in residues(output).items():
        if set(rr) != set(range(1, end+1)):
            raise ValueError(f"processed numbering mismatch on {chain}")
        for i, aa in enumerate(sequence, 1):
            expected = ONE_TO_THREE[aa]
            names = BACKBONE | set(SIDECHAINS[expected].split()) | ({"OXT"} if i == end else set())
            if set(rr[i]) != names or any(s[17:20] != expected for s in rr[i].values()):
                raise ValueError(f"processed residue mismatch on {chain}/{i}")
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("construct", choices=ENDPOINTS)
    name = parser.parse_args().construct
    sys.stdout.write(trim((PANEL / f"{name}.pdb").read_text(), name))
