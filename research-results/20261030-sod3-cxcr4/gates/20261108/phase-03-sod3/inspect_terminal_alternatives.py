#!/usr/bin/env python3
"""Compare serialised SOD3 terminal hypotheses in the common crystal-core frame."""

import argparse
import json
import math
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from build_common_core import peptide_omega, residues, xyz
from build_intact_panel import CORE, PANEL
from inspect_intact_panel import inspect_geometry


def angle(a, b, c):
    u, v = a-b, c-b
    return math.degrees(math.acos(np.clip(np.dot(u,v)/(np.linalg.norm(u)*np.linalg.norm(v)), -1., 1.)))


def compare(paths):
    original = residues(CORE.read_text())
    baseline = residues((PANEL/"SOD3_reference.pdb").read_text())
    out = {}
    for name, path, pairing in paths:
        pdb = path.read_text()
        rr = residues(pdb)
        geometry = inspect_geometry(pdb, original)
        distances = geometry["Cys219_SG_pair_distances_A"]
        sulfur = {}
        if pairing:
            for a,b in pairing.split("-"):
                points = [xyz(rr[ch][219][atom]) for ch, atom in [(a,"CB"),(a,"SG"),(b,"SG"),(b,"CB")]]
                sulfur[a+b] = {"S_S_A": distances[a+b], "C_S_S_deg": round(angle(*points[:3]),2),
                               "S_S_C_deg": round(angle(*points[1:]),2), "chi3_deg": round(math.degrees(peptide_omega(*points)),2)}
        rms = {}
        for region, positions in [("N_1_36",range(1,37)),("C_206_222",range(206,223))]:
            delta = [xyz(rr[ch][i]["CA"])-xyz(baseline[ch][i]["CA"]) for ch in rr for i in positions]
            rms[region] = round(math.sqrt(sum(np.dot(v,v) for v in delta)/len(delta)),3)
        coords = "\n".join(s[12:54] for s in pdb.splitlines() if s.startswith("ATOM  "))
        out[name] = {"ordered_atom_identity_and_xyz_sha256": sha(coords.encode("ascii")), "pair_targets": sulfur,
                     "Cys219_SG_pair_distances_A": distances, "terminal_CA_RMSD_to_open_74191_A": rms,
                     "interresidue_pairs_below_2_A": len(geometry["interresidue_pairs_below_2_A_except_peptide_CN"]),
                     "nonpositive_CA_chiral_volumes": len(geometry["nonpositive_CA_chiral_volumes"]),
                     "peptide_CN_outside_1.15_to_1.80_A": len(geometry["peptide_CN_outside_1.15_to_1.80_A"]),
                     "new_peptide_abs_omega_below_150_deg": len(geometry["new_peptide_abs_omega_below_150_deg"])}
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ab-cd", type=Path, required=True, help="trial from fit_terminal_pairing.py AB-CD")
    parser.add_argument("--ac-bd", type=Path, required=True, help="trial from fit_terminal_pairing.py AC-BD")
    args = parser.parse_args()
    cases = [("open_74191", PANEL/"SOD3_reference.pdb", None),
             ("open_74192", PANEL/"alternatives/open-74192.pdb", None),
             ("AD-BC", PANEL/"alternatives/paired-AD-BC.pdb","AD-BC"),
             ("AB-CD", args.ab_cd, "AB-CD"), ("AC-BD", args.ac_bd, "AC-BD")]
    print(json.dumps(compare(cases), indent=2))
