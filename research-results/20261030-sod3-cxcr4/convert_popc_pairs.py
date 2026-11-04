#!/usr/bin/env python3
"""Restore explicit source [ pairs_nb ] terms in a diagnostic Amber conversion.

This operates only on the checksum-verified study input. The converted topology
must still be checked against a real GROMACS rerun before production use.
"""

import argparse
import hashlib
import json
import tempfile
from pathlib import Path

import numpy as np
from openmm import app, unit
import parmed
from parmed.topologyobjects import NonbondedExceptionType

from audit_pairs_nb import parse_pairs
from audit_popc_topology import nonbonded

EXPECTED_GRO = "5ec34d5a49f208af18b20eaeb97276bd5737e3c8bf6ef265f20fde3718b3e702"


def convert(args, directory):
    raw = directory / "popc-pairs-raw.prmtop"
    normal = directory / "popc-pairs-normalized.prmtop"
    restart = directory / "popc-pairs.inpcrd"
    rows = parse_pairs(args.topology)
    if hashlib.sha256(args.coordinates.read_bytes()).hexdigest() != EXPECTED_GRO:
        raise ValueError("unexpected GROMACS coordinate checksum")
    structure = parmed.load_file(str(args.topology), xyz=str(args.coordinates))
    existing = {tuple(sorted((adjust.atom1.idx, adjust.atom2.idx))): adjust
                for adjust in structure.adjusts}
    desired = {tuple(sorted((row[0], row[1]))) for row in rows}
    if len(rows) != 45568 or len(existing) != len(structure.adjusts) or set(existing) != desired:
        raise ValueError("pairs_nb entries and ParmEd exceptions do not match exactly")
    type_cache = {}
    max_sigma_delta_angstrom = 0.0
    charge_scales = []
    for i, j, qi, qj, sigma_nm, epsilon_kj in rows:
        pair = existing[tuple(sorted((i, j)))]
        product = structure.atoms[i].charge * structure.atoms[j].charge
        if abs(product) < 1e-14:
            raise ValueError(f"cannot represent source charge product for pair {i}, {j}")
        charge_scale = qi * qj / product
        rmin = sigma_nm * 10.0 * 2.0**(1.0 / 6.0)
        mixed = 0.5 * (structure.atoms[i].sigma_14 + structure.atoms[j].sigma_14) * 2.0**(1.0 / 6.0)
        max_sigma_delta_angstrom = max(max_sigma_delta_angstrom, abs(rmin - mixed))
        if abs(rmin - mixed) > 1e-4:
            raise ValueError(f"pair sigma cannot be represented in Amber: {i}, {j}")
        key = (rmin, epsilon_kj / 4.184, charge_scale)
        if key not in type_cache:
            pair_type = NonbondedExceptionType(*key)
            structure.adjust_types.append(pair_type)
            type_cache[key] = pair_type
        pair.type = type_cache[key]
        charge_scales.append(charge_scale)
    # ParmEd's structure copy uses the exception-type indices. Claim the new
    # types before converting, or unindexed entries can silently share a type.
    structure.adjust_types.claim()
    structure.save(str(raw))
    structure.save(str(restart))
    amber = parmed.load_file(str(raw))
    normalized = 0
    for torsion in amber.dihedral_types:
        if torsion.per == 0:
            if torsion.phi_k != 0:
                raise ValueError("cannot normalize nonzero-amplitude zero-periodicity torsion")
            torsion.per = 1
            normalized += 1
    amber.save(str(normal))
    check_topology = app.AmberPrmtopFile(str(normal))
    check_system = check_topology.createSystem(nonbondedMethod=app.PME,
                                                nonbondedCutoff=1 * unit.nanometer,
                                                constraints=None, rigidWater=False)
    _, exceptions = nonbonded(check_system)
    expected = np.asarray([(row[2] * row[3], row[4], row[5]) for row in rows])
    actual = np.asarray([exceptions[tuple(sorted((row[0], row[1])))] for row in rows])
    maximum = np.max(np.abs(expected - actual), axis=0)
    # Conservative conversion tolerances for the source's rounded parameters.
    tolerances = np.array([1e-6, 1e-6, 1e-5])
    if np.any(maximum > tolerances):
        raise ValueError(f"converted exception parameters exceed tolerances: {maximum}")
    return {
        "scope": "Diagnostic conversion, not validated for production",
        "restored_source_pairs": len(rows), "exception_types": len(type_cache),
        "max_pair_rmin_rounding_difference_angstrom": max_sigma_delta_angstrom,
        "charge_scale_min": min(charge_scales), "charge_scale_max": max(charge_scales),
        "zero_amplitude_periodicities_normalized": normalized,
        "exception_max_abs_difference": dict(zip(["charge_product_e2", "sigma_nm", "epsilon_kj_mol"], maximum.tolist())),
        "exception_abs_tolerances": dict(zip(["charge_product_e2", "sigma_nm", "epsilon_kj_mol"], tolerances.tolist())),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument("coordinates", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    names = ("popc-pairs-raw.prmtop", "popc-pairs-normalized.prmtop", "popc-pairs.inpcrd")
    if any((args.output_dir / name).exists() for name in names):
        raise FileExistsError("output files already exist; use a new directory")
    with tempfile.TemporaryDirectory(dir=args.output_dir, prefix=".conversion-") as temporary:
        staging = Path(temporary)
        result = convert(args, staging)
        for name in names:
            (staging / name).replace(args.output_dir / name)
    result["files"] = {name: {"path": str(args.output_dir / name),
                              "sha256": hashlib.sha256((args.output_dir / name).read_bytes()).hexdigest()}
                       for name in names}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
