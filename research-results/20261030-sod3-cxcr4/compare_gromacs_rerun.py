#!/usr/bin/env python3
"""Compare a native GROMACS rerun with Amber forces, separating water terms.

This is a static diagnostic. GROMACS source water uses SETTLE rather than
Amber's harmonic water bond and angle forces; their direct contribution is
computed and subtracted solely for this force/energy comparison.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit


def snapshot(path):
    with path.open(encoding="utf8") as handle:
        header = handle.readline().split()
        if len(header) != 2 or header[0] != "energy_kj_mol":
            raise ValueError(f"invalid snapshot header: {path}")
        return float(header[1]), np.loadtxt(handle)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("amber_top", type=Path)
    parser.add_argument("amber_crd", type=Path)
    parser.add_argument("gromacs_components", type=Path)
    parser.add_argument("gromacs_forces", type=Path)
    parser.add_argument("openmm_snapshot", type=Path)
    parser.add_argument("gumol_snapshot", type=Path)
    args = parser.parse_args()
    top = app.AmberPrmtopFile(str(args.amber_top))
    crd = app.AmberInpcrdFile(str(args.amber_crd))
    system = top.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * unit.nanometer,
                              constraints=None, rigidWater=False)
    water = {a.index for a in top.topology.atoms() if a.residue.name == "HOH"}
    if len(water) != 15360:
        raise ValueError(f"expected 15,360 water atoms, got {len(water)}")
    isolated = mm.System()
    for _ in range(system.getNumParticles()):
        isolated.addParticle(1.0)
    isolated.setDefaultPeriodicBoxVectors(*crd.boxVectors)
    water_bonds = mm.CustomBondForce("0.5*k*(r-r0)^2")
    water_bonds.addPerBondParameter("r0")
    water_bonds.addPerBondParameter("k")
    water_angles = mm.CustomAngleForce("0.5*k*(theta-theta0)^2")
    water_angles.addPerAngleParameter("theta0")
    water_angles.addPerAngleParameter("k")
    for force in system.getForces():
        if isinstance(force, mm.HarmonicBondForce):
            for index in range(force.getNumBonds()):
                i, j, r0, k = force.getBondParameters(index)
                if i in water and j in water:
                    water_bonds.addBond(i, j, [r0, k])
        elif isinstance(force, mm.HarmonicAngleForce):
            for index in range(force.getNumAngles()):
                i, j, k, theta0, strength = force.getAngleParameters(index)
                if i in water and j in water and k in water:
                    water_angles.addAngle(i, j, k, [theta0, strength])
    if water_bonds.getNumBonds() != 10240 or water_angles.getNumAngles() != 5120:
        raise ValueError("unexpected number of harmonic water bonds or angles")
    isolated.addForce(water_bonds)
    isolated.addForce(water_angles)
    integrator = mm.VerletIntegrator(0.001 * unit.picosecond)
    context = mm.Context(isolated, integrator, mm.Platform.getPlatformByName("Reference"))
    context.setPositions(crd.positions)
    state = context.getState(getEnergy=True, getForces=True)
    water_energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    water_forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    source_energies = np.loadtxt(args.gromacs_components)
    source_values = np.loadtxt(args.gromacs_forces)
    if source_energies.shape != (9,) or source_values.shape != (1 + 3 * system.getNumParticles(),):
        raise ValueError("expected one GROMACS energy and force frame")
    source_energy = float(source_energies[-1])
    source_forces = source_values[1:].reshape(-1, 3)
    mask = np.zeros(system.getNumParticles(), dtype=bool)
    mask[list(water)] = True
    comparisons = {}
    for name, path in (("openmm", args.openmm_snapshot), ("gumol", args.gumol_snapshot)):
        energy, forces = snapshot(path)
        if forces.shape != source_forces.shape:
            raise ValueError("force dimensions do not match")
        delta = forces - water_forces - source_forces
        comparisons[name] = {
            "energy_difference_after_subtracting_water_bonded_kj_mol": energy - water_energy - source_energy,
            "force_component_rms_after_subtracting_water_bonded_kj_mol_nm": float(np.sqrt(np.mean(delta * delta))),
            "water_force_component_rms_kj_mol_nm": float(np.sqrt(np.mean(delta[mask]**2))),
            "non_water_force_component_rms_kj_mol_nm": float(np.sqrt(np.mean(delta[~mask]**2))),
            "max_atom_force_difference_kj_mol_nm": float(np.max(np.linalg.norm(delta, axis=1))),
        }
    names = ["bond", "angle", "proper_dihedral", "improper_dihedral", "lj_short_range",
             "coulomb_short_range", "coulomb_reciprocal", "potential"]
    print(json.dumps({
        "scope": "One static configuration; water harmonic terms removed for comparison only",
        "coordinate_sha256": hashlib.sha256(args.amber_crd.read_bytes()).hexdigest(),
        "gromacs_components_kj_mol": dict(zip(names, source_energies[1:].tolist())),
        "water_harmonic_bonds": water_bonds.getNumBonds(),
        "water_harmonic_angles": water_angles.getNumAngles(),
        "water_harmonic_energy_kj_mol": water_energy,
        "water_harmonic_force_component_rms_kj_mol_nm": float(np.sqrt(np.mean(water_forces * water_forces))),
        "comparisons": comparisons,
    }, indent=2))


if __name__ == "__main__":
    main()
