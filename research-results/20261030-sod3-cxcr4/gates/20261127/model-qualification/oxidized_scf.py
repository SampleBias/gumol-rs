"""Measure the feasibility of an embedded UHF starting state on one archived oxidized site."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
import pyscf
from pyscf import gto, lib, qmmm, scf

SITE = Path(__file__).resolve().parents[2] / "20261108/phase-03-sod3/metal-cluster/results/oxidized-wet-crystal.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(field_path, field_receipt, checkpoint, basis, cycles):
    field_case, = [r for r in json.loads(field_receipt.read_bytes())["cases"] if r["construct"] == "SOD3_reference"]
    if sha(field_path) != field_case["revised_field_sha256"] or sha(SITE) != field_case["geometry_sha256"]:
        raise ValueError("field or site identity differs")
    site = json.loads(SITE.read_bytes())
    mol = gto.M(atom=list(zip(site["elements"], site["final_xyz_A"], strict=True)), unit="Angstrom",
                charge=site["formal_charge"], spin=site["unpaired"], basis=basis, verbose=0, max_memory=2400)
    if mol.nelec != (209, 208) or mol.natm != 104 or checkpoint.exists():
        raise ValueError("unexpected electronic state or occupied checkpoint destination")
    with np.load(field_path, allow_pickle=False) as field:
        mf = qmmm.mm_charge(scf.UHF(mol).density_fit(auxbasis="def2-universal-jkfit"),
                            field["xyz_A"], field["charge_e"], unit="Angstrom")
    mf.chkfile = str(checkpoint)
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = 1e-8, 1e-5, cycles
    begin = time.monotonic()
    def progress(env):
        print(json.dumps({"cycle": int(env["cycle"]) + 1, "energy_Eh": float(env["e_tot"]),
                          "elapsed_s": time.monotonic() - begin}), file=sys.stderr, flush=True)
    mf.callback = progress
    energy = mf.kernel()
    spin2, multiplicity = mf.spin_square()
    if not np.isfinite([energy, spin2, multiplicity]).all():
        raise ValueError("nonfinite electronic diagnostic")
    return {"scope": "density-fitted UHF electronic starting-state feasibility; no forces or state release",
            "basis": basis, "auxiliary_basis": "def2-universal-jkfit", "pyscf": pyscf.__version__,
            "charge": mol.charge, "nelec": list(mol.nelec), "orbitals": mol.nao_nr(), "field_sha256": sha(field_path),
            "site_sha256": sha(SITE), "cycles": mf.cycles, "cycle_limit": cycles, "converged": bool(mf.converged),
            "initial_guess": mf.init_guess, "energy_Eh": float(energy), "spin_squared": float(spin2),
            "ideal_doublet_spin_squared": 0.75, "effective_multiplicity": float(multiplicity),
            "energy_tolerance_Eh": mf.conv_tol, "gradient_tolerance": mf.conv_tol_grad, "threads": lib.num_threads(),
            "elapsed_seconds": time.monotonic() - begin, "checkpoint_sha256": sha(checkpoint),
            "stability_analysis_performed": False, "accepted_reference": False}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("field", "field_receipt", "checkpoint"):
        p.add_argument(name, type=Path)
    p.add_argument("--basis", choices=["sto-3g", "def2-svp"], required=True)
    p.add_argument("--cycles", type=int, default=50)
    args = p.parse_args()
    print(json.dumps(run(args.field, args.field_receipt, args.checkpoint, args.basis, args.cycles), indent=2, allow_nan=False))
