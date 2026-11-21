#!/usr/bin/env python3
"""Compare the reduced zinc subsite with vacuum using a finite protein and solvent field."""

import argparse
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from check_zinc_dft import zinc_subsite
from metal_cluster import DATA, read_geometry


def evaluate(field):
    from pyscf import dft, gto, qmmm, __version__

    model, coords, digest = read_geometry(DATA/"results/reduced-dry-crystal.json")
    labels, elements, points, charge = zinc_subsite(model,coords)
    vacuum = json.loads((DATA/"results/zinc-dft-reduced.json").read_bytes())
    if vacuum["parent_sha256"]!=digest or vacuum["labels"]!=labels or not np.allclose(vacuum["xyz_A"],points):
        raise ValueError("vacuum and embedded subsites differ")
    with np.load(field,allow_pickle=False) as f:
        env, q = f["xyz_A"], f["charge_e"]
        construct, top, restart = (str(f[k]) for k in ("construct","topology_sha256","coordinates_sha256"))
    if (len(q)==0 or env.shape!=(len(q),3) or not np.isfinite(env).all() or not np.isfinite(q).all()
            or np.linalg.norm(env[:,None,:]-points[None,:,:],axis=2).min()<2.0):
        raise ValueError("invalid external charge field")
    mol = gto.M(atom=list(zip(elements,points)),basis="def2-svp",unit="Angstrom",charge=charge,
                spin=0, verbose=0,max_memory=1000)
    mf = dft.RKS(mol).density_fit(auxbasis="def2-universal-jfit")
    mf.xc, mf.grids.level = "pbe,pbe", 2
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle, mf.level_shift = 1.e-8,3.e-5,75,.4
    mf = qmmm.mm_charge(mf,env,q,radii=np.full(len(q),.8),unit="Angstrom")
    energy = mf.kernel()
    if not mf.converged:
        raise ValueError("embedded SCF did not converge")
    grad = mf.nuc_grad_method()
    grad.grid_response = grad.auxbasis_response = True
    force = -grad.kernel()
    if not np.isfinite(force).all() or not np.isfinite(energy):
        raise ValueError("nonfinite embedded result")
    radii = {}
    for atom in ("127.OD1","127.OD2"):
        i = labels.index(atom)
        unit = points[i]-points[labels.index("226.ZN")]
        unit /= np.linalg.norm(unit)
        bare = vacuum["force_on_O_projected_away_from_Zn_Eh_per_bohr"][atom]["PBE"]
        projection = float(force[i] @ unit)
        radii[atom] = {"vacuum":bare,"embedded":projection,"change":projection-bare}
    return {"construct":construct,"field_sha256":sha(field.read_bytes()),"topology_sha256":top,
            "coordinates_sha256":restart,"geometry_sha256":digest,"pyscf":__version__,
            "mm_atoms":len(q),"mm_charge_e":float(q.sum()),"gaussian_radius_A":.8,
            "SCF_energy_Eh":energy,"SCF_cycles":mf.cycles,"labels":labels,
            "forces_Eh_per_bohr":force.tolist(),"oxygen_radial_forces_Eh_per_bohr":radii}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("field",type=Path)
    print(json.dumps(evaluate(p.parse_args().field),indent=2,allow_nan=False))
