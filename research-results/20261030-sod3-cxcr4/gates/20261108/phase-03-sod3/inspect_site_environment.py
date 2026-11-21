#!/usr/bin/env python3
"""Check the complete environment relaxations against their input coordinates and SOD3 references."""

import itertools
import json
from types import SimpleNamespace

import numpy as np

from audit_sequence_panel import sha
from inspect_cluster_results import QM_STATE, hydrogen_changes
from metal_cluster import DATA, STATES, Z
from relax_site_environment import environment
from relax_metal_cluster import TOL


def inspect(record):
    state, group, wet = record["state"], record["environment"], record["explicit_water"]
    molecule, inputs, labels, elements, start, free, charge = environment(state,group,wet)
    final = np.array(record["final_xyz_A"])
    if (record["inputs_sha256"]!=inputs or labels!=record["labels"] or charge!=record["formal_charge"]
            or record["unpaired"]!=molecule.unpaired or record["electrons"]!=sum(Z[e] for e in elements)-charge
            or final.shape!=start.shape or not np.isfinite(final).all() or not np.allclose(start[~free],final[~free],rtol=0,atol=1.e-8)
            or not 0<=record["max_free_gradient_Eh_per_bohr"]<=TOL or not record["final_energy_Eh"]<=record["initial_energy_Eh"]):
        raise ValueError("environment record differs from pinned inputs or relaxation criteria")
    distances = molecule.distances(final[:len(molecule.labels)])
    if distances.keys()!=record["site_distances_A"].keys() or any(abs(v-record["site_distances_A"][k])>1.e-8 for k,v in distances.items()):
        raise ValueError("recorded coordination distances disagree with coordinates")
    measured = [distances["225.CU/226.ZN"],distances["225.CU/113.NE2"],
                *sorted(distances[f"226.ZN/127.OD{i}"] for i in (1,2))]
    ref = json.loads((DATA.parent/"qmmm-geometry.json").read_bytes())["qmmm"][QM_STATE[state]]
    bridge = json.loads((DATA/"qmmm-bridge-water.json").read_bytes())["states"][QM_STATE[state]]
    expected = [ref["Cu_Zn_A"],bridge["Cu_to_N213_A"],*sorted(a["distance_A"] for a in ref["Zn"] if a["element"]=="O")]
    changes = hydrogen_changes(SimpleNamespace(coords=start,labels=labels,elements=elements),final)
    delta = (np.array(measured)-expected).tolist() if group=="reference" else None
    return {"inputs_sha256":inputs,"fixed_atoms":int(sum(~free)),"atoms":len(labels),"iterations":record["iterations"],
            "max_free_gradient_Eh_per_bohr":record["max_free_gradient_Eh_per_bohr"],"hydrogen_changes":changes,
            "Cu_Zn_Cu_His_sorted_Zn_Asp_A":measured,"matched_reference_delta_A":delta,
            "reference_screen_pass":(not changes and max(map(abs,delta))<=.2) if delta is not None else None,
            "Cu_water_O_A":distances.get("225.CU/2128.O"),"Zn_water_O_A":distances.get("226.ZN/2128.O")}


def report():
    cases = {}
    for state, group, treatment in itertools.product(STATES,("reference","control"),("dry","wet")):
        key = f"{state}-{group}-{treatment}"
        data = (DATA/"environment"/(key+".json")).read_bytes()
        record = json.loads(data)
        if (record["state"],record["environment"],record["explicit_water"])!=(state,group,treatment=="wet"):
            raise ValueError("misidentified input")
        cases[key] = {"record_sha256":sha(data), **inspect(record)}
    return cases


if __name__=="__main__":
    print(json.dumps(report(),indent=2,allow_nan=False))
