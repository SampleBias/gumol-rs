#!/usr/bin/env python3
"""Compare a reference OpenMM correction to Gumol's existing tail formulas.

This does not enable tail correction in the Amber importer or validate pressure
coupling. Uses a fixed 1 nm cutoff and three nearby box volumes. The OpenMM
energy difference comes from an otherwise identical pair of systems, using the
CPU platform and CutoffPeriodic; electrostatic settings do not change the LJ
tail term. Coordinates and pair parameters must refer to the same Amber file.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit
import parmed


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("amber_top", type=Path)
    parser.add_argument("amber_crd", type=Path)
    args = parser.parse_args()
    topology = app.AmberPrmtopFile(str(args.amber_top))
    coordinates = app.AmberInpcrdFile(str(args.amber_crd))
    vectors = coordinates.boxVectors.value_in_unit(unit.nanometer)
    matrix = np.asarray(vectors, dtype=float)
    if not np.allclose(matrix, np.diag(np.diag(matrix)), atol=1e-12) or np.linalg.det(matrix) <= 0:
        raise ValueError("expected a positive orthorhombic periodic box")
    volume_nm3 = float(np.linalg.det(matrix))
    raw = parmed.amber.AmberParm(str(args.amber_top)).parm_data
    ntypes = int(raw["POINTERS"][1])
    type_ids = np.asarray(raw["ATOM_TYPE_INDEX"], dtype=int) - 1
    if min(type_ids) < 0 or max(type_ids) >= ntypes:
        raise ValueError("invalid Amber atom type index")
    counts = np.bincount(type_ids, minlength=ntypes).astype(float)
    indices = np.asarray(raw["NONBONDED_PARM_INDEX"], dtype=int).reshape(ntypes, ntypes) - 1
    if np.any(indices < 0):
        raise ValueError("unsupported non-Lennard-Jones type-pair parameter")
    a = np.asarray(raw["LENNARD_JONES_ACOEF"], dtype=float)[indices]
    b = np.asarray(raw["LENNARD_JONES_BCOEF"], dtype=float)[indices]
    pairs = counts[:, None] * counts[None, :]
    cutoff_A = 10.0
    volume_A3 = volume_nm3 * 1000.0
    energy_kcal = (2 * math.pi / volume_A3) * np.sum(
        pairs * (a / (9 * cutoff_A**9) - b / (3 * cutoff_A**3)))
    virial_kcal = (2 * math.pi / volume_A3) * np.sum(
        pairs * (4 * a / (3 * cutoff_A**9) - 2 * b / cutoff_A**3))
    conversion = (unit.kilojoule_per_mole / unit.nanometer**3 / unit.AVOGADRO_CONSTANT_NA)
    kj_mol_nm3_to_bar = (1 * conversion).value_in_unit(unit.bar)
    # PairInteraction spreads scalar tail_virial over three diagonal components.
    gumol_pressure_bar = virial_kcal * 4.184 / (3 * volume_nm3) * kj_mol_nm3_to_bar
    system = topology.createSystem(nonbondedMethod=app.CutoffPeriodic,
                                   nonbondedCutoff=1 * unit.nanometer,
                                   constraints=None, rigidWater=False)
    forces = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    if len(forces) != 1:
        raise ValueError("expected one OpenMM NonbondedForce")
    forces[0].setForceGroup(1)
    forces[0].setUseDispersionCorrection(False)
    without = mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(system))
    forces[0].setUseDispersionCorrection(True)
    platform = mm.Platform.getPlatformByName("CPU")
    integrator_on = mm.VerletIntegrator(0.001 * unit.picosecond)
    integrator_off = mm.VerletIntegrator(0.001 * unit.picosecond)
    on = mm.Context(system, integrator_on, platform, {"Threads": "2"})
    off = mm.Context(without, integrator_off, platform, {"Threads": "2"})
    results = []
    for volume_factor in (0.99, 1.0, 1.01):
        scale = volume_factor ** (1.0 / 3.0)
        box = [mm.Vec3(*row) * scale * unit.nanometer for row in matrix]
        energies = []
        for context in (on, off):
            context.setPeriodicBoxVectors(*box)
            context.setPositions(coordinates.positions)
            state = context.getState(getEnergy=True, groups={1})
            energies.append(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        results.append({"volume_nm3": volume_nm3 * volume_factor,
                        "on_minus_off_energy_kj_mol": energies[0] - energies[1]})
    derivative = ((results[2]["on_minus_off_energy_kj_mol"] - results[0]["on_minus_off_energy_kj_mol"])
                  / (results[2]["volume_nm3"] - results[0]["volume_nm3"]))
    output = {"scope": "Static dispersion diagnostic; no NPT validation",
              "amber_top_sha256": digest(args.amber_top), "amber_crd_sha256": digest(args.amber_crd),
              "atoms": len(type_ids), "cutoff_nm": 1.0, "volume_nm3": volume_nm3,
              "gumol_formula": {"energy_kj_mol": float(energy_kcal * 4.184),
                                "atomic_virial_pressure_bar": float(gumol_pressure_bar),
                                "pair_count_convention": "all ordered type counts, including self and excluded pairs"},
              "openmm": {"method": "CutoffPeriodic, CPU, on/off NonbondedForce dispersion correction",
                         "volume_points": results,
                         "pressure_from_negative_energy_volume_derivative_bar": float(-derivative * kj_mol_nm3_to_bar)},
              "pressure_conversion_kj_mol_nm3_to_bar": kj_mol_nm3_to_bar}
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
