"""Compare a Gumol single point with OpenMM on the same complete Amber box."""

import argparse
import gc
import json
import re
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

from build_scaffold import require
from condition_membrane import BASE, constraint_arrays, ensure_rigid_water, file_hash, tangent_forces


def projected_force_screen(forces, positions, box, pairs, residues, limits):
    tangent = tangent_forces(positions, forces, box, pairs)
    squared = np.sum(tangent**2, axis=1)
    starts = np.r_[0, np.flatnonzero(np.diff(residues))+1]
    counts = np.diff(np.r_[starts,len(residues)])
    rms = float(np.sqrt(squared.mean()/3))
    atom = float(np.sqrt(squared.max()))
    residue = float(np.sqrt((np.add.reduceat(squared, starts)/(3*counts)).max()))
    return {"component_rms_kJ_mol_nm": rms, "max_atom_norm_kJ_mol_nm": atom,
            "max_residue_rms_kJ_mol_nm": residue,
            "passed": rms <= limits["maximum_tangent_force_component_rms_kj_mol_nm"]
            and atom <= limits["maximum_tangent_force_atom_norm_kj_mol_nm"]
            and residue <= limits["maximum_per_residue_tangent_force_rms_kj_mol_nm"]}


def compare(package, log_path, forces_path, checkpoint=None, readback=None):
    build = json.loads((package/"build.json").read_text())
    for name in ("system.prmtop", "system.inpcrd", "import.toml"):
        require(file_hash(package/name) == build["files_sha256"][name], f"package hash differs: {name}")
    coordinates = package/"system.inpcrd"
    if checkpoint is not None or readback is not None:
        require(checkpoint is not None and readback is not None, "supply the checkpoint and its CPU readback")
        receipt = json.loads(readback.read_bytes())
        last = receipt["stages"][-1]
        require(receipt["label"] == build["label"] and receipt["topology_sha256"] == build["files_sha256"]["system.prmtop"]
                and receipt["coordinates_sha256"] == build["files_sha256"]["system.inpcrd"], "checkpoint parent differs")
        require(last["fixed_cell_screens_pass"] and last["checkpoint_measurement_only"] and last["platform"] == "CPU"
                and file_hash(checkpoint) == last["restart_sha256"], "checkpoint lacks matching fixed-cell CPU readback")
        coordinates = checkpoint
    log = log_path.read_text()
    native = json.loads(log.splitlines()[-1])
    alpha = 10*float(re.search(r"alpha = ([0-9.eE+-]+)",log)[1])
    grid = list(map(int, re.search(r"PME grid set to (\d+)x(\d+)x(\d+)",log).groups()))
    top = app.AmberPrmtopFile(str(package/"system.prmtop"))
    restart = app.AmberInpcrdFile(str(coordinates))
    system = top.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1.0*unit.nanometer, constraints=None,
                              rigidWater=False, removeCMMotion=False)
    nb, = (f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
    nb.setUseDispersionCorrection(True)
    nb.setUseSwitchingFunction(False)
    nb.setExceptionsUsePeriodicBoundaryConditions(True)
    nb.setPMEParameters(alpha, *grid)
    nb.setForceGroup(1)
    if checkpoint is not None:
        constrained = top.createSystem(constraints=app.HBonds, rigidWater=True, removeCMMotion=False)
        ensure_rigid_water(constrained, top.topology)
        pairs, _ = constraint_arrays(constrained)
        require(len(pairs) == receipt["water_constraints"]["total_constraints"], "constraint inventory differs")
        residues = np.array([a.residue.index for a in top.topology.atoms()])
        del constrained
    del top
    gc.collect()
    ctx = mm.Context(system,mm.VerletIntegrator(.001),mm.Platform.getPlatformByName("CPU"),{"Threads":"2"})
    ctx.setPeriodicBoxVectors(*restart.boxVectors)
    ctx.setPositions(restart.positions)
    state = ctx.getState(energy=True, forces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    bonded = ctx.getState(energy=True,groups={0}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    reference = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
    observed = np.loadtxt(forces_path)
    n = build["system_atoms"]
    require(observed.shape == reference.shape == (n,3) and native["atoms"] == n, "force inventory mismatch")
    require(np.isfinite(observed).all() and np.isfinite(reference).all() and np.isfinite(energy), "nonfinite single point")
    difference = observed-reference
    rms = float(np.sqrt(np.mean(difference**2)))
    atom_error = np.linalg.norm(difference,axis=1)
    delta = (native["potential_kJ_mol"]-energy)/n
    result = {"label": build["label"], "topology_sha256":build["files_sha256"]["system.prmtop"],
            "coordinate_sha256":file_hash(coordinates), "atoms":n, "alpha_per_nm":alpha,
            "grid":grid, "gumol":native, "openmm":mm.version.version, "openmm_potential_kJ_mol":energy,
            "delta_bonded_kJ_mol":native["bonded_kJ_mol"]-bonded, "delta_potential_kJ_mol_per_atom":delta,
            "force_rms_component_difference_kJ_mol_nm":rms, "max_force_vector_difference_kJ_mol_nm":float(max(atom_error)),
            "worst_amber_index":int(np.argmax(atom_error))+1, "passes_static_comparison":abs(delta)<.01 and rms<2.}
    if checkpoint is not None:
        q = restart.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        box = np.diag(restart.getBoxVectors().value_in_unit(unit.nanometer))
        require(receipt["protocol_sha256"] == file_hash(BASE), "fixed-cell limits differ from readback")
        limits = json.loads(BASE.read_text())
        result["projected_force_screens"] = {
            name: projected_force_screen(force, q, box, pairs, residues, limits)
            for name, force in (("gumol", observed), ("openmm", reference))}
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("package", type=Path)
    p.add_argument("gumol_log", type=Path)
    p.add_argument("gumol_forces", type=Path)
    p.add_argument("--checkpoint", type=Path)
    p.add_argument("--readback", type=Path)
    args = p.parse_args()
    result = compare(args.package,args.gumol_log,args.gumol_forces,args.checkpoint,args.readback)
    print(json.dumps(result, indent=2, allow_nan=False))
    if not result["passes_static_comparison"]:
        raise SystemExit("static comparison exceeds tolerance")
    if any(not screen["passed"] for screen in result.get("projected_force_screens", {}).values()):
        raise SystemExit("projected-force limits exceeded on the comparison mesh")
