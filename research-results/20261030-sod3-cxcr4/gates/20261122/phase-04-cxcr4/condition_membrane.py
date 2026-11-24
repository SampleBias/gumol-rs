"""Measure and condition a Phase 4 Amber box at fixed volume before heating."""

import argparse
import csv
import gc
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import openmm as mm
import parmed
from openmm import app, unit
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from hydration_relaxation import relax_waters
from hydrated_atoms import relax_hydrated_atoms

from build_scaffold import STUDY, require

sys.path.insert(0, str(STUDY.parents[1]/"scripts"))
from phase2_geometry import constraint_arrays, constraint_error, tangent_forces
from rigid_water_constraints import ensure_rigid_water

BASE = STUDY/"gates/20261109/phase-02-build/membrane-preparation-protocol-v1.json"


def file_hash(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def energy_descended(before, after):
    return bool(np.isfinite([before, after]).all() and after <= before + 1e-5)


def damped_integrator():
    """Dissipate motion across the whole constraint graph at fixed cell and zero temperature."""
    integrator = mm.CustomIntegrator(0.0005 * unit.picoseconds)
    integrator.addPerDofVariable("unconstrained", 0)
    integrator.addPerDofVariable("mobile", 1)
    integrator.addComputePerDof("v", "mobile*(0.85*v + dt*f/m)")
    integrator.addComputePerDof("x", "x + dt*v")
    integrator.addComputePerDof("unconstrained", "x")
    integrator.addConstrainPositions()
    integrator.addComputePerDof("v", "v + (x-unconstrained)/dt")
    integrator.addConstrainVelocities()
    return integrator


def relax_free_particles(context, positions, constraint_pairs, iterations):
    """Minimize the full potential over coordinates absent from every constraint."""
    mobile = np.ones(len(positions), dtype=bool)
    mobile[constraint_pairs.ravel()] = False
    trial = positions.copy()
    def objective(flat):
        trial[mobile] = flat.reshape(-1, 3)
        context.setPositions(trial)
        state = context.getState(energy=True, forces=True)
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
        return energy, -forces[mobile].ravel()
    fit = minimize(objective, trial[mobile].ravel(), method="L-BFGS-B", jac=True,
                   options={"maxiter": iterations, "gtol": 5., "ftol": 1e-15, "maxls": 35})
    trial[mobile] = fit.x.reshape(-1, 3)
    context.setPositions(trial)
    return {"mobile_atoms": int(mobile.sum()), "iterations": fit.nit, "evaluations": fit.nfev,
            "solver_message": str(fit.message)}


def relax_force_peaks(context, positions, box, pairs, residues, iterations):
    """Take energy-lowering tangent steps near force outliers, retaining all constraints."""
    force_unit = unit.kilojoule_per_mole/unit.nanometer
    state = context.getState(energy=True, forces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = state.getForces(asNumpy=True).value_in_unit(force_unit)
    tangent = tangent_forces(positions, forces, box, pairs)
    peaks = np.flatnonzero(np.linalg.norm(tangent,axis=1) > 35.)
    if not len(peaks):
        return {"mobile_atoms": 0, "accepted_steps": 0}
    tree = cKDTree(positions % box, boxsize=box)
    neighbors = np.unique(np.concatenate(tree.query_ball_point(positions[peaks] % box, .35)))
    mobile = np.isin(residues, residues[neighbors])
    require(np.all(mobile[pairs[:,0]] == mobile[pairs[:,1]]), "mobile region splits a constraint")
    local_ids = np.cumsum(mobile)-1
    local_pairs = local_ids[pairs[mobile[pairs[:,0]]]]
    q = positions.copy()
    accepted = 0
    step = 1e-6
    for _ in range(iterations):
        gradient = tangent_forces(q[mobile], forces[mobile], box, local_pairs)
        peak = float(np.linalg.norm(gradient, axis=1).max())
        if peak <= 35. or step < 1e-10:
            break
        scale = min(step, .001/peak)
        trial = q.copy()
        trial[mobile] += scale*gradient
        context.setPositions(trial)
        context.applyConstraints(1e-9)
        state = context.getState(energy=True, positions=True, forces=True)
        value = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if np.isfinite(value) and value < energy:
            energy = value
            q = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            forces = state.getForces(asNumpy=True).value_in_unit(force_unit)
            accepted += 1
            step = scale*1.4
        else:
            step = scale*.5
    context.setPositions(q)
    return {"initial_outliers": len(peaks), "mobile_atoms": int(mobile.sum()), "accepted_steps": accepted}


def condition(package, out, resume=None, platform_name="CPU", operation=None, resume_stage=None):
    protocol = json.loads(BASE.read_text())
    meta = json.loads((package/"build.json").read_text())
    for name, sha in meta["files_sha256"].items():
        require(file_hash(package/name) == sha, f"package checksum mismatch: {name}")
    top = app.AmberPrmtopFile(str(package/"system.prmtop"))
    restart = app.AmberInpcrdFile(str(package/"system.inpcrd"))
    xyz = restart.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    box = np.diag(restart.getBoxVectors().value_in_unit(unit.nanometer))
    system = top.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1*unit.nanometer,
                              constraints=app.HBonds, rigidWater=True, removeCMMotion=False,
                              ewaldErrorTolerance=1e-6)
    water, _ = ensure_rigid_water(system,top.topology)
    water_correction = operation in ("relax-water", "relax-water-batches", "relax-hydrated-atoms")
    if water_correction:
        water_atoms = np.array([[a.index for a in r.atoms()] for r in top.topology.residues() if r.name == "HOH"])
    require(water["waters"] == meta["water_molecules"], "rigid-water inventory differs")
    nb, = (f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
    nb.setUseDispersionCorrection(True)
    nb.setUseSwitchingFunction(False)
    nb.setExceptionsUsePeriodicBoundaryConditions(True)
    # Fixed-cell preparation grid. Verify the eventual production mesh separately.
    grid = np.ceil(box/.075).astype(int)
    alpha = np.sqrt(-np.log(2e-6))
    nb.setPMEParameters(alpha, *map(int,grid))
    pairs, distances = constraint_arrays(system)
    residues = np.array([a.residue.index for a in top.topology.atoms()])
    heavy = np.array([a.element.symbol != "H" for a in top.topology.atoms()])
    owner = residues.copy()
    with (package/"solute-atoms.tsv").open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            owner[int(row["amber_index"])-1] = -1-"ABCDG".index(row["chain"])
    heavy_owner = owner[heavy]
    starts = np.r_[0, np.flatnonzero(np.diff(residues))+1]
    restraint = mm.CustomExternalForce("0.5*k*periodicdistance(x,y,z,x0,y0,z0)^2")
    restraint.addGlobalParameter("k", 0.)
    for name in ("x0","y0","z0"):
        restraint.addPerParticleParameter(name)
    for i in np.flatnonzero(heavy[:meta["solute_atoms"]]):
        restraint.addParticle(int(i), xyz[i])
    system.addForce(restraint)
    del top, restart, nb
    gc.collect()
    damping = operation in ("damp", "damp-solute")
    integ = damped_integrator() if damping else mm.VerletIntegrator(.001)
    integ.setConstraintTolerance(1e-9)
    platform = mm.Platform.getPlatformByName(platform_name)
    properties = {"Threads": "2"} if platform_name == "CPU" else {"Precision": "mixed"}
    ctx = mm.Context(system, integ, platform, properties)
    report = {"label": meta["label"], "topology_sha256": meta["files_sha256"]["system.prmtop"],
              "coordinates_sha256": meta["files_sha256"]["system.inpcrd"], "openmm": mm.version.version,
              "preparation_grid": grid.tolist(), "alpha_per_nm": float(alpha), "water_constraints": water,
              "protocol_sha256": file_hash(BASE), "stages": []}
    tolerance = protocol["minimization_tolerance_kj_mol_nm"]
    schedule = [(n, k, tolerance) for n, k in ((0,1000), (10,1000), (240,1000), (250,100), (500,0), (1000,0))]
    first_stage = 0
    if resume is not None:
        previous = json.loads((resume/"conditioning.json").read_bytes())
        for key in report.keys() - {"stages"}:
            require(previous[key] == report[key], f"resume input differs: {key}")
        history = previous["stages"]
        if resume_stage is not None:
            require(0 <= resume_stage < len(history) and history[resume_stage]["stage"] == resume_stage,
                    "requested restart stage is unavailable")
            history = history[:resume_stage+1]
        for stage in history:
            before, after = stage["energy_before_kJ_mol"], stage["energy_after_kJ_mol"]
            require(energy_descended(before, after)
                    and stage["constraint_relative_error_after_readback"] <= protocol["maximum_constraint_relative_error"],
                    f"cannot resume through stage {stage['stage']} because its descent or geometry check failed")
        last = history[-1]
        first_stage = last["stage"] + 1
        if operation == "refine":
            require(first_stage == len(schedule) and not last["fixed_cell_screens_pass"],
                    "refinement requires a completed schedule with excessive residual forces")
            schedule = [(1000, 0, 1.0)]
        elif operation == "relax-free":
            refined = first_stage == len(schedule)+1 and last.get("minimizer_tolerance_kJ_mol_nm") == 1.
            require((refined or "local_tangent_relaxation" in last) and last["restraint_k"] == 0
                    and not last["fixed_cell_screens_pass"] and not last.get("checkpoint_measurement_only"),
                    "free-particle relaxation requires an unrestrained refinement endpoint with residual peaks")
            schedule = [(160, 0, 5.)]
        elif operation == "relax-peaks":
            require("free_particle_minimization" in last and not last["fixed_cell_screens_pass"],
                    "tangent relaxation requires the free-particle result with residual force peaks")
            schedule = [(250, 0, 35.)]
        elif damping or water_correction:
            require(last["restraint_k"] == 0 and not last["fixed_cell_screens_pass"],
                    "damped relaxation requires an unrestrained checkpoint with residual forces")
            if water_correction:
                lengths = (100 if operation == "relax-hydrated-atoms" else 80,)*8
            else:
                lengths = (20, 80, 400, 1000) if operation == "damp-solute" else (100, 400, 1000, 2000)
            schedule = [(n, 0, None) for n in lengths]
        elif operation == "measure":
            require(last["restraint_k"] == 0, "measure an unrestrained checkpoint")
            schedule = [(0, 0, tolerance)]
        else:
            require(0 < first_stage < len(schedule) and not last["fixed_cell_screens_pass"], "no pending stage")
            schedule = schedule[first_stage:]
        checkpoint = resume/f"stage-{last['stage']}.inpcrd"
        require(file_hash(checkpoint) == last["restart_sha256"], "resume checkpoint checksum mismatch")
        saved_restart = app.AmberInpcrdFile(str(checkpoint))
        saved_box = np.diag(saved_restart.getBoxVectors().value_in_unit(unit.nanometer))
        require(np.allclose(saved_box, box, atol=1e-7, rtol=0), "resume cell differs")
        xyz = saved_restart.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        require(constraint_error(xyz,box,pairs,distances) <= protocol["maximum_constraint_relative_error"],
                "resume constraint check failed")
        report["stages"] = history
        report["resumed_from_sha256"] = last["restart_sha256"]
    ctx.setPositions(xyz)
    if damping:
        ctx.setVelocities(np.zeros_like(xyz))
        if operation == "damp-solute":
            mobility = np.zeros_like(xyz)
            mobility[:meta["solute_atoms"]] = 1.
            integ.setPerDofVariableByName("mobile", mobility)
    if operation != "measure":
        ctx.applyConstraints(1e-9)
    # Save an early checkpoint before attempting the longer Phase 2 preparation stages.
    for stage, (iterations,k,tolerance) in enumerate(schedule, start=first_stage):
        ctx.setParameter("k", float(k))
        # A measurement or rejected water move has one geometry. Repeated
        # mixed-precision energy reductions can differ even when no particle moved.
        before = None
        if iterations and not water_correction:
            before = ctx.getState(energy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        details = {}
        if water_correction:
            q = ctx.getState(positions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            if operation == "relax-hydrated-atoms":
                correction = relax_hydrated_atoms(ctx, q, box, water_atoms, pairs, residues, protocol, iterations)
                details["hydrated_atom_relaxation"] = correction
            else:
                correction = relax_waters(ctx, q, box, water_atoms, protocol, operation == "relax-water-batches")
                details["rigid_water_relaxation"] = correction
            if correction.get("selected_fraction"):
                before = correction["initial_energy_kJ_mol"]
        elif damping:
            integ.step(iterations)
            details["damped_relaxation"] = {"steps": iterations, "step_ps": .0005, "velocity_retention": .85,
                                            "mobile_atoms": meta["solute_atoms"] if operation == "damp-solute" else len(xyz),
                                            "operation": operation}
        elif operation == "relax-peaks":
            q = ctx.getState(positions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            details["local_tangent_relaxation"] = relax_force_peaks(ctx, q, box, pairs, residues, iterations)
        elif operation == "relax-free":
            q = ctx.getState(positions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            details["free_particle_minimization"] = relax_free_particles(ctx, q, pairs, iterations)
        elif iterations:
            mm.LocalEnergyMinimizer.minimize(ctx, tolerance, iterations)
            ctx.applyConstraints(1e-9)
        state = ctx.getState(energy=True, positions=True, forces=True)
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if before is None:
            before = energy
        q = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
        tangent = tangent_forces(q, forces, box, pairs)
        squares = np.sum(tangent*tangent, axis=1)
        local = np.sqrt(np.add.reduceat(squares, starts)/(3*np.diff(np.r_[starts,len(q)])))
        points = cKDTree(q[heavy] % box,boxsize=box)
        close = points.query_pairs(protocol["minimum_intermolecular_heavy_distance_nm"],output_type="ndarray")
        bad = int(np.sum(heavy_owner[close[:,0]] != heavy_owner[close[:,1]]))
        crd = out/f"stage-{stage}.inpcrd"
        save = parmed.amber.Rst7(natom=len(q),title="CXCR4 fixed-cell preparation")
        save.coordinates = q*10
        save.box = [*(box*10), 90., 90., 90.]
        save.write(str(crd))
        saved = app.AmberInpcrdFile(str(crd)).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        err = constraint_error(saved,box,pairs,distances)
        rms, peak, residue_peak = float(np.sqrt(np.mean(squares)/3)), float(np.sqrt(squares.max())), float(local.max())
        finite_descent = energy_descended(before, energy)
        passed = bool(k == 0 and finite_descent and not bad and err <= protocol["maximum_constraint_relative_error"]
                      and rms <= protocol["maximum_tangent_force_component_rms_kj_mol_nm"]
                      and peak <= protocol["maximum_tangent_force_atom_norm_kj_mol_nm"]
                      and residue_peak <= protocol["maximum_per_residue_tangent_force_rms_kj_mol_nm"])
        report["stages"].append({**details, "stage": stage, "platform": platform_name, "maximum_iterations": iterations, "restraint_k": k,
                                 "minimizer_tolerance_kJ_mol_nm": tolerance, "checkpoint_measurement_only": operation == "measure",
                                 "energy_before_kJ_mol": before, "energy_after_kJ_mol": energy,
                                 "constraint_relative_error_after_readback": err, "intermolecular_heavy_pairs_below_2A": bad,
                                 "tangent_component_rms_kJ_mol_nm": rms, "max_atom_norm_kJ_mol_nm": peak,
                                 "max_residue_rms_kJ_mol_nm": residue_peak, "max_force_amber_index": int(np.argmax(squares))+1,
                                 "max_rms_amber_residue": int(np.argmax(local))+1,
                                 "restart_sha256": file_hash(crd), "fixed_cell_screens_pass": passed})
        tmp = out/"conditioning.tmp"
        tmp.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        tmp.replace(out/"conditioning.json")
        if not finite_descent or err > protocol["maximum_constraint_relative_error"]:
            raise ValueError("energy descent or serialized rigid geometry failed")
        if passed:
            break
        if water_correction and not correction.get("selected_fraction"):
            break
    return report["stages"][-1]["fixed_cell_screens_pass"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--resume", type=Path, help="directory containing the previous report and its last restart")
    parser.add_argument("--resume-stage", type=int, help="select a saved stage from the restart directory")
    parser.add_argument("--platform", choices=("CPU", "CUDA"), default="CPU")
    followup = parser.add_mutually_exclusive_group()
    followup.add_argument("--refine", dest="operation", action="store_const", const="refine", help="use a tighter unrestrained minimizer tolerance after the full schedule")
    followup.add_argument("--damp", dest="operation", action="store_const", const="damp", help="dissipate residual forces across the whole unrestrained system at fixed cell")
    followup.add_argument("--damp-solute", dest="operation", action="store_const", const="damp-solute", help="relax the coupled protein atoms and check residuals on all particles")
    followup.add_argument("--relax-water", dest="operation", action="store_const", const="relax-water", help="relax rigid water residues with high projected forces")
    followup.add_argument("--relax-water-batches", dest="operation", action="store_const", const="relax-water-batches", help="fit local rigid-water shells and verify energy and water residuals across the full box")
    followup.add_argument("--relax-hydrated-atoms", dest="operation", action="store_const", const="relax-hydrated-atoms", help="adjust high-force unconstrained atoms and neighboring rigid waters together")
    followup.add_argument("--measure", dest="operation", action="store_const", const="measure", help="remeasure a serialized unrestrained restart without moving atoms")
    followup.add_argument("--relax-free", dest="operation", action="store_const", const="relax-free", help="relax atoms outside the constraint graph after the tighter schedule")
    followup.add_argument("--relax-peaks", dest="operation", action="store_const", const="relax-peaks", help="relax complete residues near residual force peaks with constraints")
    args = parser.parse_args()
    if (args.operation is not None or args.resume_stage is not None) and args.resume is None:
        parser.error("follow-up actions require --resume")
    args.output.mkdir(exist_ok=False)
    if not condition(args.package, args.output, args.resume, args.platform, args.operation, args.resume_stage):
        raise SystemExit("fixed-cell screens remain open (see conditioning.json)")
