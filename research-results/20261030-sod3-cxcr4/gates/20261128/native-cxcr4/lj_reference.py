"""Measure the Lennard-Jones pair and dispersion energies separately on the pinned endpoints."""
import argparse
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

from endpoint_reference import ARMS, check, read, sha, write


def run(topology, work, output):
    frames = {}
    geometries = {}
    top_digest = sha(topology)
    for arm in ARMS:
        target = work / arm
        info = read(target / "input.json")
        geometries[arm] = sha(target / "geometry.npz")
        check(top_digest == info["sha256"]["topology"] and geometries[arm] == info["geometry_sha256"],
              "different topology or geometry")
        with np.load(target / "geometry.npz") as frame:
            frames[arm] = frame["positions_angstrom"] / 10, frame["cell_angstrom"] / 10
    amber = app.AmberPrmtopFile(str(topology))
    full = amber.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer,
                              constraints=None, rigidWater=False, removeCMMotion=False)
    source, = [f for f in full.getForces() if isinstance(f, mm.NonbondedForce)]
    system = mm.System()
    lj = mm.NonbondedForce()
    system.addForce(lj)
    lj.setNonbondedMethod(lj.CutoffPeriodic)
    lj.setCutoffDistance(1.0 * unit.nanometer)
    lj.setUseSwitchingFunction(False)
    lj.setExceptionsUsePeriodicBoundaryConditions(True)
    for i in range(full.getNumParticles()):
        system.addParticle(full.getParticleMass(i))
        _, sigma, epsilon = source.getParticleParameters(i)
        lj.addParticle(0., sigma, epsilon)
    for i in range(source.getNumExceptions()):
        a, b, _, sigma, epsilon = source.getExceptionParameters(i)
        lj.addException(a, b, 0., sigma, epsilon)
    del full, source, amber
    result = {arm: {} for arm in ARMS}
    system.setDefaultPeriodicBoxVectors(*[mm.Vec3(*v) * unit.nanometer for v in frames[ARMS[0]][1]])
    for tail in (False, True):
        lj.setUseDispersionCorrection(tail)
        ctx = mm.Context(system, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName("Reference"))
        for arm, (q, cell) in frames.items():
            ctx.setPeriodicBoxVectors(*[mm.Vec3(*v) * unit.nanometer for v in cell])
            ctx.setPositions(q * unit.nanometer)
            energy = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            check(np.isfinite(energy), "nonfinite LJ energy")
            result[arm]["lj_including_tail" if tail else "lj_pairs"] = energy
        del ctx
    for terms in result.values():
        terms["lj_tail"] = terms["lj_including_tail"] - terms["lj_pairs"]
    write(output, dict(openmm=mm.version.version, platform="Reference", unit="kJ/mol", energies=result,
                       topology_sha256=top_digest, geometry_sha256=geometries))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("topology", "work", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    run(args.topology, args.work, args.output)
