#!/usr/bin/env python3
"""Compare Gumol and OpenMM forces on the same Amber coordinates."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

from compare_popc_conversion import evaluate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("amber_top", type=Path)
    parser.add_argument("amber_crd", type=Path)
    parser.add_argument("gumol_snapshot", type=Path)
    parser.add_argument("--ewald-error-tolerance", type=float, default=1e-7)
    parser.add_argument("--openmm-snapshot", type=Path,
                        help="write OpenMM energy and forces to a new file")
    args = parser.parse_args()
    if not 0 < args.ewald_error_tolerance < 1:
        parser.error("--ewald-error-tolerance must be between 0 and 1")
    topology = app.AmberPrmtopFile(str(args.amber_top))
    coordinates = app.AmberInpcrdFile(str(args.amber_crd))
    system = topology.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * unit.nanometer,
                                   constraints=None, rigidWater=False)
    nonbonded = [force for force in system.getForces() if isinstance(force, mm.NonbondedForce)]
    if len(nonbonded) != 1:
        raise ValueError("expected one NonbondedForce")
    nonbonded[0].setUseDispersionCorrection(False)
    nonbonded[0].setEwaldErrorTolerance(args.ewald_error_tolerance)
    energy, forces, components = evaluate(system, coordinates.positions, coordinates.boxVectors)
    if args.openmm_snapshot:
        with args.openmm_snapshot.open("x", encoding="utf8") as snapshot:
            snapshot.write(f"energy_kj_mol {energy:.12f}\n")
            np.savetxt(snapshot, forces, fmt="%.12f")
    with args.gumol_snapshot.open(encoding="utf8") as snapshot:
        header = snapshot.readline().split()
        if len(header) != 2 or header[0] != "energy_kj_mol":
            raise ValueError("invalid Gumol snapshot header")
        gumol_energy = float(header[1])
        gumol_forces = np.loadtxt(snapshot)
    if gumol_forces.shape != forces.shape:
        raise ValueError("Gumol and OpenMM force arrays differ in shape")
    delta = gumol_forces - forces
    print(json.dumps({
        "scope": "One static Amber configuration, not a dynamics comparison",
        "coordinate_file": str(args.amber_crd),
        "coordinate_sha256": hashlib.sha256(args.amber_crd.read_bytes()).hexdigest(),
        "atoms": len(forces), "openmm_pme_error_tolerance": args.ewald_error_tolerance,
        "cutoff_nm": 1.0, "openmm_dispersion_correction": False,
        "constraint_projection_during_force_evaluation": False,
        "openmm_energy_kj_mol": energy, "gumol_energy_kj_mol": gumol_energy,
        "gumol_minus_openmm_energy_kj_mol": gumol_energy - energy,
        "openmm_energy_components_kj_mol": components,
        "force_component_rms_difference_kj_mol_nm": float(np.sqrt(np.mean(delta * delta))),
        "openmm_force_component_rms_kj_mol_nm": float(np.sqrt(np.mean(forces * forces))),
        "max_atom_force_difference_kj_mol_nm": float(np.max(np.linalg.norm(delta, axis=1))),
    }, indent=2))


if __name__ == "__main__":
    main()
