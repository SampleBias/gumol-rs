#!/usr/bin/env python3
"""Identify the bridging imidazole and nearest modeled waters in the published SOD3 geometries."""

import argparse
import json
import math
from pathlib import Path

from compare_qmmm_geometry import PDF_SHA, STATES, coordinates


def inspect(pdf):
    tables = coordinates(pdf)
    elems = [[a[1] for a in tables[state]] for state in STATES]
    if elems[1][213] != "H" or elems[1][:213] + elems[1][214:] != elems[0]:
        raise ValueError("tables differ beyond the added hydrogen at S2 row 214")
    output = {}
    for state, atoms in tables.items():
        reduced = state == "reduced_protonated"
        # S2 inserts H214 on N213. The other four ring atoms retain their sequential correspondence.
        ring = [209, 210, 211, 213, 215 if reduced else 214]
        sites = [atoms[j-1] for j in ring]
        if [s[1] for s in sites] != ["C", "N", "C", "N", "C"]:
            raise ValueError("imidazole row identities differ")
        lengths = [math.dist(a[2], b[2]) for a,b in zip(sites, sites[1:]+sites[:1])]
        if not all(1.20 < v < 1.53 for v in lengths):
            raise ValueError("rows do not form an imidazole ring")
        centers = {e: xyz for _,e,xyz in atoms if e in ("Cu","Zn")}
        n_delta, n_eps = atoms[209][2], atoms[212][2]
        nearby_h = [row for row,element,pos in atoms if element == "H" and math.dist(pos,n_eps) < 1.20]
        if nearby_h != ([214] if reduced else []):
            raise ValueError("unexpected ring protonation")
        waters = []
        for row, e, p in atoms:
            if e != "O":
                continue
            h = [j for j, sym, v in atoms if sym == "H" and math.dist(p,v) < 1.20]
            if len(h) == 2 and not any(sym == "C" and math.dist(p,v) < 1.6 for _,sym,v in atoms):
                waters.append((row, h, p))
        nearest = {}
        for name, center in centers.items():
            dist, row, hydrogens = min((math.dist(center,p), row, h) for row,h,p in waters)
            nearest[name] = {"oxygen_row": row, "hydrogen_rows": hydrogens, "distance_A": round(dist,3)}
        output[state] = {"ring_rows": ring, "ring_edges_A": [round(v,3) for v in lengths],
                         "Zn_to_N210_A": round(math.dist(centers["Zn"],n_delta),3),
                         "Cu_to_N213_A": round(math.dist(centers["Cu"],n_eps),3),
                         "N213_attached_H_rows": nearby_h, "waters_recognized": len(waters),
                         "nearest_water": nearest}
    return {"source_doi": "10.1021/acs.jpcb.7b03589.s001", "source_sha256": PDF_SHA, "states": output}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    print(json.dumps(inspect(parser.parse_args().pdf), indent=2))
