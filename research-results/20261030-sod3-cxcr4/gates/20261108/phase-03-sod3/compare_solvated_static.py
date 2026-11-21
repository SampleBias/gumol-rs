#!/usr/bin/env python3
"""Compare one full-box Gumol single point with OpenMM at the same Amber coordinates."""

import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha


def compare(package, energy_file, forces_file, matched_pme=False):
    from openmm import Context, NonbondedForce, Platform, VerletIntegrator, app, unit, version

    top = app.AmberPrmtopFile(str(package/"system.prmtop"))
    restart = app.AmberInpcrdFile(str(package/"system.inpcrd"))
    system = top.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1.*unit.nanometer,
                              constraints=None, rigidWater=False, removeCMMotion=False)
    q = next(f for f in system.getForces() if isinstance(f,NonbondedForce))
    q.setUseDispersionCorrection(False)
    q.setEwaldErrorTolerance(1.e-5)
    log = energy_file.read_text()
    explicit_pme = None
    if matched_pme:
        alpha = float(re.search(r"alpha = ([0-9.eE+-]+)", log)[1])*10
        grid = [int(x) for x in re.search(r"PME grid set to (\d+)x(\d+)x(\d+)", log).groups()]
        q.setPMEParameters(alpha,*grid)
        explicit_pme = {"alpha_per_nm":alpha,"grid":grid}
    q.setForceGroup(1)
    ctx = Context(system,VerletIntegrator(.001),Platform.getPlatformByName("CPU"),{"Threads":"2"})
    ctx.setPeriodicBoxVectors(*restart.boxVectors)
    ctx.setPositions(restart.positions)
    state = ctx.getState(getEnergy=True,getForces=True)
    ref_energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    ref_bonded = ctx.getState(getEnergy=True,groups={0}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    ref = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
    energy = json.loads(energy_file.read_text().splitlines()[-1])
    forces = np.loadtxt(forces_file)
    if energy["atoms"]!=len(ref) or ref.shape!=forces.shape or not all(np.isfinite(x).all() for x in (ref,forces,ref_energy,ref_bonded)):
        raise ValueError("invalid energy or force records")
    error = np.linalg.norm(forces-ref,axis=1)
    with (package/"solute-atoms.tsv").open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    metals = [int(r["amber_index"])-1 for r in rows if r["atom"] in ("CU","ZN")]
    worst = int(error.argmax())
    rms = float(np.sqrt(np.mean((forces-ref)**2)))
    delta = energy["potential_kJ_mol"]-ref_energy
    return {"construct":json.loads((package/"build.json").read_bytes())["construct"],"openmm":version.version,"matched_pme":explicit_pme,
            "topology_sha256":sha((package/"system.prmtop").read_bytes()),"coordinates_sha256":sha((package/"system.inpcrd").read_bytes()),
            "gumol":energy,"openmm_potential_kJ_mol":ref_energy,"openmm_bonded_kJ_mol":ref_bonded,
            "delta_bonded_kJ_mol":energy["bonded_kJ_mol"]-ref_bonded,"delta_energy_kJ_mol_atom":delta/len(ref),
            "rms_force_component_error_kJ_mol_nm":rms,"max_force_vector_error_kJ_mol_nm":float(error.max()),
            "worst_amber_index":worst+1,"worst_solute_atom":rows[worst] if worst<len(rows) else None,
            "max_reference_force_norm_kJ_mol_nm":float(np.linalg.norm(ref,axis=1).max()),
            "metal_force_vector_errors_kJ_mol_nm":error[metals].tolist(),
            "screen_pass":bool(abs(delta)/len(ref)<.01 and rms<2. and max(error[metals])<2.)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("package",type=Path)
    p.add_argument("gumol_energy",type=Path)
    p.add_argument("gumol_forces",type=Path)
    p.add_argument("--matched-pme",action="store_true")
    args=p.parse_args()
    print(json.dumps(compare(args.package,args.gumol_energy,args.gumol_forces,args.matched_pme),indent=2,allow_nan=False))
