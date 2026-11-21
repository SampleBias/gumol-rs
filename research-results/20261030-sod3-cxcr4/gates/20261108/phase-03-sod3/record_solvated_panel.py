#!/usr/bin/env python3
"""Combine package, CLI, atom-graph, and cross-engine evidence for the same four inputs."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from fit_metal_springs import DONORS, METALS

LOG_LABELS = {
    "SOD3_reference": "reference",
    "SOD3_C195S_mature": "C195S",
    "SOD3_R213G_mature": "R213G",
    "SOD3_N180A_R186A_mature": "control",
}

def metal_sites(package, point):
    from openmm import app, unit

    with (package/"solute-atoms.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    indices = {(r["chain"], f'{r["mature_or_hetero"]}.{r["atom"]}'): int(r["amber_index"]) for r in rows}
    ions = [r for r in rows if r["atom"] in ("CU","ZN")]
    errors = {int(r["amber_index"]): error for r, error in
              zip(ions, point["metal_force_vector_errors_kJ_mol_nm"], strict=True)}
    restart = app.AmberInpcrdFile(str(package/"system.inpcrd"))
    xyz = restart.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    box = np.asarray(restart.getBoxVectors().value_in_unit(unit.angstrom))
    if not np.allclose(box, np.diag(box.diagonal())):
        raise ValueError("the solvated panel uses orthorhombic cells")
    sites = {}
    for chain in "ABCD":
        atoms = {metal: indices[chain, metal] for metal in METALS}
        distances = {}
        for left, right in (*DONORS, ("225.CU","113.NE2"), METALS):
            vector = xyz[indices[chain, left]-1] - xyz[indices[chain, right]-1]
            vector -= box.diagonal()*np.rint(vector/box.diagonal())
            distances[f"{left}/{right}"] = float(np.linalg.norm(vector))
        sites[chain] = {"amber_indices": atoms, "distances_A": distances,
                        "force_vector_errors_kJ_mol_nm": {m: errors[i] for m,i in atoms.items()}}
    return sites


def collect(packages, logs):
    report = {}
    for name, label in LOG_LABELS.items():
        package = packages/name
        build = json.loads((package/"build.json").read_bytes())
        readback = json.loads((logs/f"readback-{label}.json").read_bytes())
        point = json.loads((logs/f"result-{label}.json").read_bytes())
        cli = json.loads((logs/f"valid-{label}.json").read_bytes())
        hashes = {filename: sha((package/filename).read_bytes())
                  for filename in ("system.prmtop", "system.inpcrd", "solute-atoms.tsv")}
        if (cli["operation"]!="validate" or cli["status"]!="ok" or cli["atoms"]!=build["particles"]
                or point["gumol"]["atoms"]!=cli["atoms"] or cli["steps"]!=0
                or name!=readback["construct"] or name!=point["construct"] or name!=build["construct"]
                or not point["matched_pme"]
                or hashes!=build["files_sha256"] or hashes!=readback["files_sha256"]
                or point["topology_sha256"]!=readback["files_sha256"]["system.prmtop"]
                or point["coordinates_sha256"]!=readback["files_sha256"]["system.inpcrd"]
                or (package/"import.toml").read_bytes()!=Path(__file__).with_name("solvated-import.toml").read_bytes()):
            raise ValueError(f"inconsistent inputs for {name}")
        cli["input"] = f"{name}/import.toml"
        report[name] = {"package":build,"gumol_validate":cli,
                        "import_sha256":sha((package/"import.toml").read_bytes()),
                        "diagnostics":(logs/f"valid-{label}.log").read_text().splitlines(),
                        "readback":readback,"single_point":point,"metal_sites":metal_sites(package,point)}
    return report


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packages",type=Path)
    p.add_argument("logs",type=Path)
    args=p.parse_args()
    print(json.dumps(collect(args.packages,args.logs),indent=2,allow_nan=False))
