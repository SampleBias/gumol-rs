"""Check embedded zinc forces against finite differences of independent total-energy evaluations."""

import argparse
import json
from pathlib import Path

import numpy as np

from compare_hydrated_field import BOHR_A, DATA, dft_solver, geometry, gfn, metal_gradient


def compare(evaluate, xyz, i):
    _, force = evaluate(xyz,True)
    direction = force/np.linalg.norm(force)
    step = .002
    delta = np.zeros_like(xyz)
    delta[i] = direction*step*BOHR_A
    plus, _ = evaluate(xyz+delta,False)
    minus, _ = evaluate(xyz-delta,False)
    projection = (minus-plus)/(2*step)
    error = abs(projection-force@direction)
    if not np.isfinite(error) or error>1.e-5:
        raise ValueError(f"embedded force differs from the total-energy derivative by {error:g}")
    return {"step_bohr":step,"direction":direction.tolist(),"force_Eh_per_bohr":force.tolist(),
            "plus_Eh":plus,"minus_Eh":minus,"energy_projection_Eh_per_bohr":projection,"error_Eh_per_bohr":error}


def checks(binary):
    from pyscf import gto,qmmm

    examples = {}
    for name in ("reference","control"):
        model, xyz, _ = geometry("wet-"+name)
        i = model.labels.index("226.ZN")
        with np.load(DATA/"environment"/(name+"-field.npz"),allow_pickle=False) as field:
            charges = field["xyz_A"],field["charge_e"]
        def xtb_energy_force(coords, want_force):
            energy,force = gfn(binary,model.elements,coords,[i],charges)
            return energy,force[0]
        result = compare(xtb_energy_force,xyz,i)
        translation = np.array([.7,-.4,.9])
        base_energy, _ = xtb_energy_force(xyz,False)
        moved_energy,moved_force = gfn(binary,model.elements,xyz+translation,[i],
                                       (charges[0]+translation,charges[1]))
        change = float(np.linalg.norm(moved_force[0]-result["force_Eh_per_bohr"]))
        if abs(moved_energy-base_energy)>1.e-7 or change>1.e-7:
            raise ValueError("xTB QM and external-charge coordinates do not translate together")
        examples["GFN2-"+name] = {**result,"common_translation_A":translation.tolist(),
                                  "translation_energy_change_Eh":moved_energy-base_energy,
                                  "translation_force_change_Eh_per_bohr":change}

    xyz = np.array([[0.,0.,0.],[0.,0.,2.1],[.77,0.,2.67],[-.77,0.,2.67]])
    field = np.array([[3.2,.6,-.4],[-3.6,.8,.3]])
    charges = [.48,-.67]
    def pbe_energy_force(coords, want_force):
        mol = gto.M(atom=list(zip(("Zn","O","H","H"),coords)), unit="Angstrom", basis="def2-svp",
                    charge=2, spin=0, verbose=0)
        solver = qmmm.mm_charge(dft_solver(mol),field,charges,unit="Angstrom")
        solver.conv_tol,solver.conv_tol_grad = 1.e-11,1.e-7
        energy = solver.kernel()
        if not solver.converged:
            raise ValueError("embedded test SCF failed")
        return energy, -metal_gradient(solver,[0])[0] if want_force else None
    examples["PBE-Zn-water"] = {**compare(pbe_energy_force,xyz,0),"xyz_A":xyz.tolist(),
                                "external_xyz_A":field.tolist(),"charges_e":charges}
    return examples


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("xtb",type=Path)
    print(json.dumps(checks(p.parse_args().xtb),indent=2,allow_nan=False))
