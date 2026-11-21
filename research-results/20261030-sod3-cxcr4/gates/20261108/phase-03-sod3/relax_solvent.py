#!/usr/bin/env python3
"""Relax solvent clashes around the fixed tetramer and retain a distinct Amber restart."""

import argparse
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha


def write_restart(path, xyz, box):
    with path.open("x") as out:
        print("SOD3 diagnostic, fixed solute and relaxed flexible solvent",file=out)
        print(f"{len(xyz):6d}",file=out)
        values = xyz.ravel()
        for i in range(0,len(values),6):
            print("".join(f"{v:12.7f}" for v in values[i:i+6]),file=out)
        print("".join(f"{v:12.7f}" for v in (*np.diag(box),90.,90.,90.)),file=out)


def minimize(package, out, iterations):
    from openmm import Context, LocalEnergyMinimizer, NonbondedForce, Platform, VerletIntegrator, app, unit

    m = json.loads((package/"build.json").read_bytes())
    for name, digest in m["files_sha256"].items():
        if sha((package/name).read_bytes()) != digest:
            raise ValueError(f"input checksum mismatch for {name}")
    top = app.AmberPrmtopFile(str(package/"system.prmtop"))
    crd = app.AmberInpcrdFile(str(package/"system.inpcrd"))
    system = top.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1.*unit.nanometer,
                              constraints=None,rigidWater=False,removeCMMotion=False)
    nb = next(f for f in system.getForces() if isinstance(f,NonbondedForce))
    nb.setUseDispersionCorrection(False)
    nb.setEwaldErrorTolerance(1.e-5)
    fixed = m["solute_atoms"]
    for i in range(fixed):
        system.setParticleMass(i,0.)
    ctx = Context(system,VerletIntegrator(.001),Platform.getPlatformByName("CPU"),{"Threads":"2"})
    ctx.setPeriodicBoxVectors(*crd.boxVectors)
    ctx.setPositions(crd.positions)
    def measure():
        s = ctx.getState(getForces=True,getEnergy=True)
        f = s.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)[fixed:]
        norms = np.linalg.norm(f,axis=1)
        return {"potential_kJ_mol":s.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
                "solvent_force_RMS_component_kJ_mol_nm":float(np.sqrt(np.mean(f*f))),
                "solvent_max_force_kJ_mol_nm":float(norms.max()),"max_force_amber_index":int(norms.argmax())+fixed+1}
    initial = measure()
    LocalEnergyMinimizer.minimize(ctx,tolerance=100.,maxIterations=iterations)
    final = measure()
    xyz = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    old = crd.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    box = np.array(crd.getBoxVectors().value_in_unit(unit.angstrom))
    if (np.max(np.abs(xyz[:fixed]-old[:fixed]))>1.e-6 or not np.isfinite(xyz).all() or
            not final["potential_kJ_mol"]<initial["potential_kJ_mol"] or
            not final["solvent_max_force_kJ_mol_nm"]<initial["solvent_max_force_kJ_mol_nm"]):
        raise ValueError("solvent relaxation failed the energy, mobility, or clash check")
    write_restart(out,xyz,box)
    check = app.AmberInpcrdFile(str(out))
    if (not np.allclose(check.getPositions(asNumpy=True).value_in_unit(unit.angstrom),xyz,rtol=0,atol=1.e-7)
            or not np.allclose(check.getBoxVectors().value_in_unit(unit.angstrom),box,rtol=0,atol=1.e-7)):
        raise ValueError("solvent-relaxed restart coordinates or box changed on readback")
    return {"construct":m["construct"],"fixed_solute_atoms":fixed,"maximum_iterations":iterations,
            "input_sha256":m["files_sha256"],"restart_sha256":sha(out.read_bytes()),"initial":initial,"final":final,
            "max_fixed_solute_displacement_A":float(np.max(np.linalg.norm(xyz[:fixed]-old[:fixed],axis=1))),
            "solvent_displacement_RMS_A":float(np.sqrt(np.mean(np.sum((old[fixed:]-xyz[fixed:])**2,axis=1))))}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("package",type=Path)
    p.add_argument("new_restart",type=Path)
    p.add_argument("--iterations",type=int,default=60)
    args=p.parse_args()
    if args.iterations<=0 or args.new_restart.exists():
        p.error("specify a positive iteration limit and a new restart path")
    print(json.dumps(minimize(args.package,args.new_restart,args.iterations),indent=2,allow_nan=False))
