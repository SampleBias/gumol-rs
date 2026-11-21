"""Compare matched frozen electrostatic environments on the two hydrated SOD3 sites."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.spatial.distance import cdist

from audit_amber_endpoints import digest
from check_metal_dft import dft_solver
from fit_metal_springs import METALS
from metal_cluster import BOHR_A, DATA
from metal_grid_response import metal_gradient
from probe_pbe_transfer import geometry
from refit_metal_springs import checked_probe


def gfn(binary, elements, xyz, indices, charges=None):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        atoms = "".join(f"{e} {x:.12f} {y:.12f} {z:.12f}\n"
                        for e, (x,y,z) in zip(elements, xyz, strict=True))
        (work/"site.xyz").write_text(f"{len(xyz)}\nSOD3\n"+atoms)
        args = [str(binary.resolve()), "site.xyz", "--gfn", "2", "--chrg", "2", "--uhf", "0",
                "--acc", "0.01", "--grad"]
        if charges is not None:
            centers, values = charges
            rows = "".join(f"{q:.14f} {x:.12f} {y:.12f} {z:.12f} 99\n"
                           for q,(x,y,z) in zip(values,centers/BOHR_A,strict=True))
            (work/"site.pc").write_text(f"{len(values)}\n"+rows)
            (work/"field.inp").write_text("$embedding\n input=site.pc\n$end\n")
            args += ["--input", "field.inp"]
        output = subprocess.run(args, cwd=work, check=True, capture_output=True, text=True)
        if ("convergence criteria satisfied" not in output.stdout or
                (charges is not None and not (work/"pcgrad").is_file())):
            raise ValueError("xTB did not converge or did not apply embedding")
        lines = (work/"gradient").read_text().splitlines()
        n = len(xyz)
        coords = [line.split() for line in lines[2:2+n]]
        if ([row[-1].upper() for row in coords] != [e.upper() for e in elements]
                or not np.allclose(np.array([r[:3] for r in coords], float)*BOHR_A, xyz, atol=2.e-6, rtol=0)
                or len(lines)!=2*n+3 or lines[-1]!="$end"):
            raise ValueError("xTB gradient geometry or atom order differs")
        grad = np.array([line.split() for line in lines[2+n:-1]], float)
        force = -grad[indices]
        if grad.shape!=(n,3) or not np.isfinite(grad).all():
            raise ValueError("invalid xTB gradient")
        energy = float(next(s for s in output.stdout.splitlines() if "| TOTAL ENERGY" in s).split()[3])
        if not np.isfinite(energy):
            raise ValueError("invalid xTB total energy")
        return energy,force


def evaluate(case, checkpoint, binary):
    from pyscf import __version__, gto, qmmm
    from pyscf.scf import chkfile

    env = DATA/"environment"
    group = case.removeprefix("wet-")
    if group not in ("reference","control"):
        raise ValueError("expected hydrated reference or control")
    model, xyz, _ = geometry(case)
    probe, field = env/(case+".json"), env/(group+"-field.npz")
    labels, _, (vac_pbe, vac_gfn) = checked_probe(probe, case)
    indices = [labels.index(m) for m in METALS]
    provenance = json.loads((env/("embedded-"+group+".json")).read_bytes())
    with np.load(field,allow_pickle=False) as f:
        centers, values = f["xyz_A"], f["charge_e"]
        if (digest(field)!=provenance["field_sha256"] or
                any(str(f[k])!=provenance[k] for k in ("construct","topology_sha256","coordinates_sha256"))):
            raise ValueError("field identity differs from archived package")
    if centers.shape!=(len(values),3) or not len(values) or not np.isfinite(values).all():
        raise ValueError("invalid field")
    nearest = float(cdist(xyz,centers).min())
    if not np.isfinite(nearest) or nearest<2.0:
        raise ValueError("external charges overlap the QM region")

    _, bare = gfn(binary, model.elements, xyz, indices)
    replay = np.linalg.norm(bare-vac_gfn,axis=1)
    if max(replay)>1.e-5:
        raise ValueError(f"standalone xTB vacuum forces differ from tblite: {replay}")
    _, embedded = gfn(binary, model.elements, xyz, indices, (centers,values))
    mol = gto.Mole()
    mol.atom, mol.unit, mol.basis = list(zip(model.elements,xyz)), "Angstrom", "def2-svp"
    mol.charge, mol.spin, mol.max_memory = 2, 0, 1700
    mol.verbose, mol.stdout = 4, sys.stderr
    mol.build()
    old, state = chkfile.load_scf(str(checkpoint))
    if (old.nelec!=mol.nelec or old.ao_labels()!=mol.ao_labels() or not gto.same_basis_set(old,mol)
            or not np.allclose(old.atom_coords(),mol.atom_coords(),rtol=0,atol=1.e-9)
            or abs(state["e_tot"]-json.loads(probe.read_bytes())["SCF_energy_Eh"])>1.e-7):
        raise ValueError("initial density does not belong to this vacuum reference")
    solver = qmmm.mm_charge(dft_solver(mol), centers, values, unit="Angstrom")
    solver.stdout = sys.stderr
    energy = solver.kernel(dm0=solver.init_guess_by_chkfile(str(checkpoint),project=False))
    if not solver.converged or not np.isfinite(energy):
        raise ValueError("embedded PBE SCF failed")
    pbe = -metal_gradient(solver, indices)
    if pbe.shape!=(2,3) or not np.isfinite(pbe).all():
        raise ValueError("invalid embedded PBE force")
    distances = np.linalg.norm(pbe-embedded,axis=1)
    ver = subprocess.check_output([str(binary.resolve()),"--version"],text=True,stderr=subprocess.STDOUT)
    return {"case":case,"vacuum_probe_sha256":digest(probe),"field_sha256":digest(field),
            "pyscf":__version__,"xtb_version":next(s.strip() for s in ver.splitlines() if "xtb version" in s),
            "xtb_binary_sha256":digest(binary),"external_atoms":len(values),"nearest_QM_MM_A":nearest,
            "charge":2,"unpaired":0,"metal_order":METALS,"xtb_MM_hardness_au":99,
            "PBE_SCF_energy_Eh":energy,"PBE_SCF_cycles":solver.cycles,
            "GFN2_vacuum_replay_error_Eh_per_bohr":replay.tolist(),
            "PBE_embedded_force_Eh_per_bohr":pbe.tolist(),"GFN2_embedded_force_Eh_per_bohr":embedded.tolist(),
            "PBE_environment_change_Eh_per_bohr":np.linalg.norm(pbe-vac_pbe,axis=1).tolist(),
            "GFN2_environment_change_Eh_per_bohr":np.linalg.norm(embedded-bare,axis=1).tolist(),
            "method_separation_Eh_per_bohr":distances.tolist(),"joint_error_lower_bound_Eh_per_bohr":(distances/2).tolist()}


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case",choices=("wet-reference","wet-control"))
    p.add_argument("vacuum_checkpoint",type=Path)
    p.add_argument("xtb",type=Path)
    p.add_argument("output",type=Path)
    a = p.parse_args()
    result = evaluate(a.case,a.vacuum_checkpoint,a.xtb)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
