#!/usr/bin/env python3
"""Compare the independent cutoff audit to MCPB's installed selection code.

Requires AmberTools' Python and AMBERHOME. MCPB's get_ms_ids returns a union
of selected donor atom ids, so this checks the union only, not per-metal bonds,
QM chemistry or force-field parameters.
"""

import argparse
import hashlib
import json
from pathlib import Path

from pymsmt.mcpb import gene_model_files
from pymsmt.mol.pdbio import get_atominfo_fpdb

from audit_sod3_mcpb_coordination import audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cluster_dir", type=Path)
    parser.add_argument("states_toml", type=Path)
    parser.add_argument("--cutoff-A", type=float, default=2.8)
    args = parser.parse_args()
    results = audit(args.cluster_dir, args.states_toml, args.cutoff_A)
    records = []
    for model in results["models"]:
        molecule, atom_ids, _ = get_atominfo_fpdb(str(args.cluster_dir / model["file"]))
        ions = [model["metals"][metal]["ion_atom_serial"] for metal in ("CU", "ZN")]
        actual = set(gene_model_files.get_ms_ids(molecule, atom_ids, ions, args.cutoff_A, [])[0])
        expected = {a["atom_serial"] for site in model["metals"].values() for a in site["cutoff_selected"]}
        if actual != expected:
            raise ValueError(f"MCPB donor union differs from audit for {model['file']}")
        records.append({"file": model["file"], "cluster_sha256": model["sha256"],
                        "selected_atom_serials": sorted(actual), "union_matches_audit": True})
    source = Path(gene_model_files.__file__)
    print(json.dumps({"scope": "MCPB selected donor-id union check; not a parameterization",
                      "mcpb_source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                      "states_sha256": results["states_sha256"], "cutoff_A": args.cutoff_A,
                      "models": records}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
