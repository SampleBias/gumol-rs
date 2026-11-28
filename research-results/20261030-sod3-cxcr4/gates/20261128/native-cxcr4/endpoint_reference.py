"""Recover the pinned native endpoints and evaluate the two prespecified OpenMM Reference meshes."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

import numpy as np
import openmm as mm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parents[1] / "20261126/phase-07-qualification"
sys.path.insert(0, str(HERE.parents[4] / "scripts"))
from phase2_membrane_pressure import configure_reference_pme
from study_backup import verify_backup

RESTART = PREVIOUS / "cxcr4-rtx-ordered-restart.json"
LIMITS = PREVIOUS / "cxcr4-conditioned-force-refinement.json"
GRIDS = {"coarse": (768, 810, 1024), "fine": (800, 840, 1050)}
ARMS = ("physiologic", "thermal")
SHAPE = (266965, 3)
CLASSES = ("HarmonicBondForce", "HarmonicAngleForce", "PeriodicTorsionForce", "NonbondedForce")
LABELS = ("bonds", "angles", "torsions", "direct_nonbonded")
ENERGY = unit.kilojoule_per_mole
FORCE = ENERGY / unit.nanometer


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def write(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)
        stream.write("\n")


def decode(rows):
    bits = np.asarray(rows, dtype="S16")
    check(bits.ndim == 2 and bits.shape[1] == 3 and np.all(np.char.str_len(bits) == 16),
          "invalid checkpoint bit array")
    values = np.frombuffer(bytes.fromhex(bits.tobytes().decode("ascii")), dtype=">f8").reshape(bits.shape)
    check(np.isfinite(values).all(), "nonfinite checkpoint")
    return values.astype(np.float64)


def frame_for(backup, target, arm):
    receipt = next(a for a in read(RESTART)["arms"] if a["arm"] == arm)
    proof = verify_backup(backup, receipt["terminal_sha256"])
    segment = backup / "segment-2"
    spec = read(segment / "spec.json")
    checkpoint = segment / "checkpoint.json"
    pins = {k: sha(segment / f) for k, f in (("checkpoint", "checkpoint.json"), ("spec", "spec.json"),
            ("topology", "system.prmtop"), ("coordinates", "system.inpcrd"), ("worker", "worker"))}
    check(proof["end"] == 32 and proof["run_complete"] and
          pins["checkpoint"] == receipt["split_vs_uninterrupted"]["checkpoint.json"]["segmented_sha256"] and
          pins["spec"] == receipt["spec_sha256"] and pins["worker"] == receipt["worker_sha256"] and
          all(pins[k] == spec["inputs"][k]["sha256"] for k in ("topology", "coordinates")) and
          spec["temperature_k"] == receipt["target_k"] and spec["backend"] == "strict-gpu", "input identity")
    outer = read(checkpoint)
    inner = json.loads(json.loads(outer["payload"])["phase"])
    ph = inner["phase"]
    q, cell = decode(ph["position_bits"]), decode(ph["cell_bits"])
    check(ph["step"] == "32" and ph["input_sha256"] == pins["topology"] and
          ph["cell_shape"] == "orthorhombic" and q.shape == SHAPE and cell.shape == (3, 3) and
          np.array_equal(cell, np.diag(cell.diagonal())) and np.min(cell.diagonal()) > 20, "frame identity")
    check(inner["input_bundle_sha256"] == sha(segment / "control.json"), "force setting bundle")
    np.savez(target / "geometry.npz", positions_angstrom=q, cell_angstrom=cell)
    return dict(arm=arm, step=32, thermostat_setting_K=spec["temperature_k"], sha256=pins,
                cell_angstrom=cell.diagonal().tolist(), terminal_sha256=receipt["terminal_sha256"],
                particle_signature_sha256=ph["particle_signature_sha256"], structure_sha256=inner["structure_sha256"],
                positions_angstrom_le_f64_sha256=hashlib.sha256(q.astype("<f8").tobytes()).hexdigest(),
                settings_bundle_sha256=inner["input_bundle_sha256"])


def context(system, nb, grid, positions, cell):
    configure_reference_pme(system, grid)
    vectors = [mm.Vec3(*row) * unit.nanometer for row in cell]
    system.setDefaultPeriodicBoxVectors(*vectors)
    ctx = mm.Context(system, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(positions * unit.nanometer)
    alpha, *mesh = nb.getPMEParametersInContext(ctx)
    check(tuple(mesh) == grid and alpha == 4.5, "unexpected PME parameters")
    return ctx


def prepare(backup, target, arm):
    target.mkdir()
    info = frame_for(backup, target, arm)
    with np.load(target / "geometry.npz") as frame:
        q, cell = frame["positions_angstrom"] / 10, frame["cell_angstrom"] / 10
    model = app.AmberPrmtopFile(str(backup / "segment-2/system.prmtop"))
    system = model.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1*unit.nanometer,
                                constraints=None, rigidWater=False, removeCMMotion=False)
    inventory = [type(f).__name__ for f in system.getForces()]
    check(sorted(inventory) == sorted(CLASSES) and system.getNumParticles() == len(q), "Amber force inventory")
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    for f in system.getForces():
        f.setForceGroup(CLASSES.index(type(f).__name__))
    nb.setReciprocalSpaceForceGroup(4)
    ctx = context(system, nb, (64, 64, 64), q, cell)
    direct = ctx.getState(getForces=True, groups={0, 1, 2, 3}).getForces(asNumpy=True).value_in_unit(FORCE)
    terms = {name: ctx.getState(getEnergy=True, groups={i}).getPotentialEnergy().value_in_unit(ENERGY)
             for i, name in enumerate(LABELS)}
    # Check the charge-only reciprocal reconstruction against the original complete topology.
    calibration = ctx.getState(getForces=True, getEnergy=True)
    force = calibration.getForces(asNumpy=True).value_in_unit(FORCE)
    charges = [nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(len(q))]
    masses = [system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(len(q))]
    with (target / "frame.npz").open("xb") as out:
        np.savez(out, q=q, cell=cell, direct=direct, charges=charges, masses=masses)
    info.update(geometry_sha256=sha(target / "geometry.npz"), frame_sha256=sha(target / "frame.npz"),
                direct_terms_kj_mol=terms, openmm=mm.version.version, numpy=np.__version__)
    f, e = reciprocal(target, (64, 64, 64), info)
    ferr = float(np.max(np.abs(f - force)))
    eerr = abs(e + sum(terms.values()) - calibration.getPotentialEnergy().value_in_unit(ENERGY))
    check(ferr < 1e-8 and eerr < 1e-6, f"split reference calibration failed: {ferr}, {eerr}")
    info.update(calibration_max_force_error_kj_mol_nm=ferr, calibration_energy_error_kj_mol=eerr)
    write(target / "input.json", info)


def reciprocal(target, grid, info):
    path = target / "frame.npz"
    check(sha(path) == info["frame_sha256"] and mm.version.version == info["openmm"], "prepared frame changed")
    with np.load(path, allow_pickle=False) as frame:
        q, cell, direct, masses, charges = (frame[k] for k in ("q", "cell", "direct", "masses", "charges"))
    system, nb = mm.System(), mm.NonbondedForce()
    system.addForce(nb)
    nb.setIncludeDirectSpace(False)
    for mass, charge in zip(masses, charges, strict=True):
        system.addParticle(mass)
        nb.addParticle(charge, 1., 0.)
    ctx = context(system, nb, grid, q, cell)
    state = ctx.getState(getForces=True, getEnergy=True)
    forces = direct + state.getForces(asNumpy=True).value_in_unit(FORCE)
    energy = state.getPotentialEnergy().value_in_unit(ENERGY)
    check(forces.shape == SHAPE and np.isfinite(forces).all() and np.isfinite(energy), "invalid mesh result")
    return forces, energy


def measure(target, level):
    start = time.monotonic()
    info = read(target / "input.json")
    forces, energy = reciprocal(target, GRIDS[level], info)
    path = target / (level + ".npy")
    with path.open("xb") as out:
        np.save(out, forces, allow_pickle=False)
    terms = {**info["direct_terms_kj_mol"], "reciprocal_pme": energy}
    write(target / (level + ".json"), dict(mesh=GRIDS[level], alpha_per_nm=4.5, platform="Reference",
          openmm=mm.version.version, forces_sha256=sha(path), input_sha256=sha(target / "input.json"),
          energy_terms_kj_mol=terms, total_potential_kj_mol=sum(terms.values()), force_unit="kJ/mol/nm",
          wall_seconds=time.monotonic()-start, peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))


def compare(target):
    limits = read(LIMITS)["force_limits"]
    arrays = []
    for level, mesh in GRIDS.items():
        meta = read(target / (level + ".json"))
        path = target / (level + ".npy")
        check(meta["input_sha256"] == sha(target / "input.json") and meta["forces_sha256"] == sha(path)
              and tuple(meta["mesh"]) == mesh, "changed mesh result")
        arrays.append(np.load(path, allow_pickle=False))
    coarse, fine = arrays
    bound = limits["reference_force_convergence_absolute_kj_mol_nm"] + abs(fine) * limits["reference_force_convergence_relative"]
    delta = abs(coarse - fine)
    ratio = delta / bound
    worst = np.unravel_index(ratio.argmax(), SHAPE)
    def detail(i, j):
        return dict(atom_one_based=int(i)+1, axis="xyz"[j], coarse=float(coarse[i,j]),
                    fine=float(fine[i,j]), difference=float(delta[i,j]), limit=float(bound[i,j]))
    failures = [detail(i, j) for i, j in np.argwhere(delta > bound)]
    write(target / "convergence.json", dict(components=int(fine.size), failures=failures,
          max_ratio=float(ratio[worst]), worst=detail(*worst), max_abs_difference=float(delta.max()),
          passed=not failures, force_unit="kJ/mol/nm"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", *GRIDS, "compare"))
    parser.add_argument("work", type=Path)
    parser.add_argument("arm", choices=ARMS)
    parser.add_argument("--backup", type=Path)
    args = parser.parse_args()
    target = args.work / args.arm
    if args.action == "prepare":
        if not args.backup:
            parser.error("prepare requires --backup")
        prepare(args.backup, target, args.arm)
    elif args.action == "compare":
        compare(target)
    else:
        measure(target, args.action)
