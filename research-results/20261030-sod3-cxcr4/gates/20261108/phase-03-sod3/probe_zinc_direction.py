"""Independent finite-energy check of the disputed dry Zn-subsite force component."""

import argparse
import json
import sys

import numpy as np

from audit_amber_endpoints import digest
from check_zinc_dft import zinc_subsite
from metal_cluster import BOHR_A, DATA, read_geometry


def evaluate(method, basis):
    from pyscf import __version__, df, dft, gto, scf
    from pyscf.data.elements import chemcore
    from pyscf.mp.dfmp2_native import DFRMP2

    parent = DATA/"results/reduced-dry-crystal.json"
    reference = DATA/"results/zinc-dft-reduced.json"
    molecule, coords, identity = read_geometry(parent)
    labels, elements, site, charge = zinc_subsite(molecule,coords)
    ref = json.loads(reference.read_bytes())
    if (ref["parent_sha256"]!=identity or ref["labels"]!=labels or ref["elements"]!=elements or
            ref["charge"]!=charge or ref["spin"]!=0 or not np.allclose(site,ref["xyz_A"],rtol=0,atol=1.e-9)):
        raise ValueError("zinc subsite differs from archived geometry or state")
    i = labels.index("226.ZN")
    forces = {k:np.array(ref[k+"_forces_Eh_per_bohr"])[i] for k in ("PBE","GFN2-xTB")}
    difference = forces["PBE"]-forces["GFN2-xTB"]
    direction = difference/np.linalg.norm(difference)
    series = []
    dm = None
    for step in (.004,-.004,.002,-.002):
        xyz = site.copy()
        xyz[i] += step*BOHR_A*direction
        mol = gto.M(atom=list(zip(elements,xyz)),basis=basis,charge=charge,spin=0,unit="Angstrom",
                    max_memory=1000,verbose=0)
        if method=="MP2":
            jkfit = df.make_auxbasis(mol)
            mpfit = df.make_auxbasis(mol,mp2fit=True)
            hf = scf.RHF(mol).density_fit(auxbasis=jkfit)
        else:
            jkfit = "def2-universal-jfit"
            hf = dft.RKS(mol).density_fit(auxbasis=jkfit)
            hf.xc, hf.grids.level = "pbe,pbe", 2
        hf.conv_tol, hf.conv_tol_grad, hf.max_cycle = 1.e-10,1.e-6,120
        energy = hf.kernel(dm0=dm)
        if not hf.converged:
            raise ValueError("SCF did not converge")
        dm = hf.make_rdm1()
        nocc = mol.nelec[0]
        gap = float(hf.mo_energy[nocc]-hf.mo_energy[nocc-1])
        record = {"step_bohr":step,"SCF_energy_Eh":float(energy),"gap_Eh":gap}
        if method=="MP2":
            frozen = chemcore(mol)
            mp = DFRMP2(hf,frozen=frozen,auxbasis=mpfit)
            mp.kernel()
            record.update(correlation_Eh=float(mp.e_corr),frozen_orbitals=int(frozen))
            energy = mp.e_tot
            del mp
        if not np.isfinite(energy) or gap<=0:
            raise ValueError("invalid energy or closed-shell orbital gap")
        record["total_Eh"] = float(energy)
        series.append(record)
        print(method,basis,step,float(energy),file=sys.stderr,flush=True)
    energies = {r["step_bohr"]:r["total_Eh"] for r in series}
    projected = {h:(energies[-h]-energies[h])/(2*h) for h in (.004,.002)}
    if abs(projected[.002]-projected[.004])>5.e-5:
        raise ValueError("zinc directional force is step dependent")
    return {"reference_sha256":digest(reference),"parent_sha256":identity,"pyscf":__version__,
            "atoms":len(site),"charge":charge,"unpaired":0,"method":method,"orbital_basis":basis,
            "scf_auxbasis":jkfit,"correlation_auxbasis":mpfit if method=="MP2" else None,
            "direction":direction.tolist(),"energy_records":series,"force_by_step_Eh_per_bohr":projected,
            "archived_projection_Eh_per_bohr":{k:float(v@direction) for k,v in forces.items()}}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method",choices=("MP2","PBE"))
    parser.add_argument("basis",choices=("def2-svp","def2-tzvp"))
    args = parser.parse_args()
    print(json.dumps(evaluate(args.method,args.basis),indent=2,allow_nan=False))
