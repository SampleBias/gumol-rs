"""Time a fixed OpenMM NPT workload on the pinned reference membrane start. Engineering only."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import statistics
import subprocess
import time

import numpy as np
import openmm as mm
from openmm import app, unit

PINS = {"system.prmtop": "6f1185b581a461e4af7bb34ad9c93a3a1bcfb0e9d47b2d40673b4bc3cac567dc",
        "system.inpcrd": "910350c7429648a41181ffb859cb1ab22cb43ef5ccc97b732cef50cfc8a8fa1b"}
MESH = (270, 270, 360)
WARMUP, BLOCK, BLOCKS = 100, 200, 3


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def prepare(path):
    require(all(sha(path / name) == pin for name, pin in PINS.items()), "Amber input digest differs")
    coordinates = app.AmberInpcrdFile(str(path / "system.inpcrd"))
    topology = app.AmberPrmtopFile(str(path / "system.prmtop"))
    system = topology.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * unit.nanometer,
                                   constraints=app.HBonds, rigidWater=True, flexibleConstraints=True, removeCMMotion=False)
    # This flexible-water Amber topology stores HOH angles instead of explicit H–H bonds.
    atoms = list(topology.topology.atoms())
    distances = {}
    for i in range(system.getNumConstraints()):
        a, b, length = system.getConstraintParameters(i)
        if atoms[a].residue.name in ("HOH", "WAT"):
            distances[tuple(sorted((a, b)))] = length.value_in_unit(unit.nanometer)
    angles, = [force for force in system.getForces() if isinstance(force, mm.HarmonicAngleForce)]
    for i in range(angles.getNumAngles()):
        a, o, b, theta, _ = angles.getAngleParameters(i)
        if atoms[o].residue.name in ("HOH", "WAT"):
            require(atoms[a].element == atoms[b].element == app.element.hydrogen and atoms[o].element == app.element.oxygen
                    and atoms[a].residue == atoms[o].residue == atoms[b].residue, "unexpected water angle")
            u, v = (distances[tuple(sorted(pair))] for pair in ((a, o), (o, b)))
            system.addConstraint(a, b, math.sqrt(u*u + v*v - 2*u*v*math.cos(theta.value_in_unit(unit.radian))))
    nb, = [force for force in system.getForces() if isinstance(force, mm.NonbondedForce)]
    nb.setUseDispersionCorrection(True)
    nb.setPMEParameters(4.5 / unit.nanometer, *MESH)
    nb.setUseSwitchingFunction(False)
    system.setDefaultPeriodicBoxVectors(*coordinates.boxVectors)
    require(system.getNumParticles() == 266965 and system.getNumConstraints() == 235151, "unexpected system inventory")
    return system, coordinates, nb


def snapshot(context):
    state = context.getState(getEnergy=True)
    energies = [e.value_in_unit(unit.kilojoule_per_mole) for e in (state.getPotentialEnergy(), state.getKineticEnergy())]
    box = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
    require(np.isfinite(energies).all() and energies[1] > 0 and np.array_equal(box, np.diag(box.diagonal()))
            and np.min(box.diagonal()) > 2, "invalid energy or membrane cell")
    return {"step": context.getStepCount(), "time_ps": state.getTime().value_in_unit(unit.picosecond),
            "potential_kj_mol": energies[0], "kinetic_kj_mol": energies[1], "box_nm": box.diagonal().tolist()}


def arm(path, temperature, seed):
    system, coords, nb = prepare(path)
    pressure = mm.MonteCarloMembraneBarostat(1 * unit.bar, 0 * unit.bar * unit.nanometer, temperature * unit.kelvin,
                                             mm.MonteCarloMembraneBarostat.XYIsotropic,
                                             mm.MonteCarloMembraneBarostat.ZFree, 4)
    pressure.setRandomNumberSeed(seed + 1)
    system.addForce(pressure)
    integrator = mm.LangevinMiddleIntegrator(temperature, 10 / unit.picosecond, 1 * unit.femtosecond)
    integrator.setConstraintTolerance(1e-6)
    integrator.setRandomNumberSeed(seed + 2)
    platform = mm.Platform.getPlatformByName("CUDA")
    props = {"Precision": "mixed", "DeviceIndex": "0", "UseCpuPme": "false", "DeterministicForces": "true"}
    context = mm.Context(system, integrator, platform, props)
    active = {key: platform.getPropertyValue(context, key) for key in props}
    require(context.getPlatform().getName() == "CUDA" and active == props, "CUDA platform properties differ")
    context.setPositions(coords.positions)
    context.applyConstraints(1e-6)
    context.setVelocitiesToTemperature(temperature * unit.kelvin, seed)
    context.applyVelocityConstraints(1e-6)
    integrator.step(WARMUP)
    warmup = snapshot(context)
    measurements = []
    for block in range(BLOCKS):
        begin = time.monotonic()
        integrator.step(BLOCK)
        end = snapshot(context)
        seconds = time.monotonic() - begin
        require(seconds > 0 and end["step"] == WARMUP + (block + 1) * BLOCK
                and math.isclose(end["time_ps"], end["step"] * .001, abs_tol=1e-9), "timed block clock differs")
        measurements.append({"wall_seconds": seconds, "ns_per_day": BLOCK * 1e-6 * 86400 / seconds, "endpoint": end})
    checkpoint = context.createCheckpoint()
    integrator.step(4)
    context.loadCheckpoint(checkpoint)
    restored = snapshot(context)
    require(restored["step"] == end["step"] and restored["time_ps"] == end["time_ps"]
            and np.array_equal(restored["box_nm"], end["box_nm"])
            and max(abs(restored[k] - end[k]) for k in ("potential_kj_mol", "kinetic_kj_mol")) < 0.1,
            "same-device checkpoint readback differs")
    integrator.step(4)
    resumed = snapshot(context)
    require(resumed["step"] == end["step"] + 4, "restored context failed to advance")
    alpha, *mesh = nb.getPMEParametersInContext(context)
    require(mesh == list(MESH) and abs(alpha - 4.5) < 1e-6,
            "effective PME parameters differ")
    return {"temperature_k": temperature, "atoms": system.getNumParticles(), "constraints": system.getNumConstraints(),
            "seeds": [seed, seed + 1, seed + 2], "properties": active, "warmup": warmup, "blocks": measurements,
            "median_ns_per_day": statistics.median(b["ns_per_day"] for b in measurements),
            "effective_pme_mesh": mesh, "effective_alpha_per_nm": alpha,
            "checkpoint_sha256": hashlib.sha256(checkpoint).hexdigest(), "restored_endpoint": restored, "resumed": resumed}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    if args.prepare_only:
        system, _, _ = prepare(args.model)
        print(json.dumps({"atoms": system.getNumParticles(), "constraints": system.getNumConstraints()}))
    else:
        gpu = subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version,memory.total",
                                       "--format=csv,noheader,nounits"], text=True).strip()
        require("RTX PRO 6000" in gpu and "\n" not in gpu, "expected one RTX PRO 6000")
        results = []
        for temp, seed in [(310.15, 137), (330.0, 1391)]:
            result = arm(args.model, temp, seed)
            print("BENCHMARK_ARM " + json.dumps(result, allow_nan=False), flush=True)
            results.append(result)
        print("BENCHMARK_COMPLETE " + json.dumps({"kind": "openmm-cuda-feasibility-v1", "gpu": gpu,
              "openmm": mm.version.version, "worker_sha256": sha(Path(__file__)), "input_sha256": PINS,
              "steps_per_block": BLOCK, "warmup_steps": WARMUP, "timestep_fs": 1, "study_eligible": False,
              "temperatures_k": [r["temperature_k"] for r in results]}, allow_nan=False), flush=True)
