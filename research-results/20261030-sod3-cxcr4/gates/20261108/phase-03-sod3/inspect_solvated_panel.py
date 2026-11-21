#!/usr/bin/env python3
"""Read an exported Amber package and compare its complete solute graph with the source."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import AA, sha
from build_model_targets import build as targets
from build_solvated_panel import prepare_solute, residue_templates
from metal_cluster import DATA


def inspect(package, field_path=None):
    from openmm import NonbondedForce, PeriodicTorsionForce, app, unit
    from openmm.app.internal.amber_file_parser import PrmtopLoader

    m = json.loads((package/"build.json").read_bytes())
    if any(sha((package/name).read_bytes())!=digest for name,digest in m["files_sha256"].items()):
        raise ValueError("package checksum mismatch")
    params = PrmtopLoader(str(package/"system.prmtop"))
    restart = app.AmberInpcrdFile(str(package/"system.inpcrd"))
    coords = restart.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    box = np.array(restart.getBoxVectors().value_in_unit(unit.angstrom))
    names = [x.strip() for x in params.getAtomNames()]
    res_ids = np.array([params.getResidueNumber(i) for i in range(len(names))])
    charges, masses = np.array(params.getCharges()), np.array(params.getMasses())
    with (package/"solute-atoms.tsv").open() as stream:
        rows = list(csv.DictReader(stream,delimiter="\t"))
    n = len(rows)
    if (coords.shape!=(m["particles"],3) or len(names)!=len(coords) or not np.isfinite(coords).all()
            or not np.allclose(box,np.diag(np.array(m["box_nm"])*10)) or np.min(masses)<=0
            or n!=m["solute_atoms"] or abs(charges.sum())>2.e-5):
        raise ValueError("invalid atom inventory, charge, coordinates or cell")
    ff, model, templates, provenance = prepare_solute(m["construct"])
    if provenance!=m["source"]:
        raise ValueError("solute provenance mismatch")
    heavy = []
    seq = {chain:[] for chain in "ABCD"}
    for i,(row,atom) in enumerate(zip(rows,model.topology.atoms(),strict=True)):
        r = atom.residue
        expected = (str(i+1),r.chain.id,r.id,r.name,atom.name,templates[r.index])
        if (tuple(row.values())!=expected or atom.name!=names[i] or res_ids[i]!=r.index+1
                or params.getResidueLabel(iAtom=i).strip()!=r.name):
            raise ValueError(f"Amber atom identity mismatch at {i+1}: {row}")
        if atom.element.symbol!="H":
            heavy.append(i)
        if atom.name=="CA" and r.chain.id in seq:
            seq[r.chain.id].append(AA[r.name])
    sequence = targets()["targets"][m["construct"]]["candidate_mature_sequence"]
    if any("".join(s)!=sequence for s in seq.values()):
        raise ValueError("exported protein sequence differs from target")
    initial = np.array(model.positions.value_in_unit(unit.angstrom))
    coord_error = float(np.max(np.abs(initial[heavy]-coords[heavy])))
    if coord_error>1.e-5:
        raise ValueError(f"solute heavy-atom coordinates changed: {coord_error}")
    edges = {tuple(sorted((a.index,b.index))) for a,b in model.topology.bonds()}
    amber_edges = {tuple(sorted((i,j))) for bonds in (params.getBondsWithH(),params.getBondsNoH())
                   for i,j,*_ in bonds if min(i,j)<n}
    if edges!=amber_edges:
        raise ValueError("exported solute bond graph differs from source")
    bridges = [tuple(sorted([rows[i]["chain"]+rows[i]["mature_or_hetero"],
                             rows[j]["chain"]+rows[j]["mature_or_hetero"]])) for i,j in edges if names[i]==names[j]=="SG"]
    glycosidic = sum(rows[i]["chain"]!=rows[j]["chain"] and {names[i],names[j]}=={"ND2","C1"} for i,j in edges)
    if len(bridges)!=10 or glycosidic!=4:
        raise ValueError("incomplete disulfides or Asn89 glycosylation")
    remaining = Counter(params.getResidueLabel(iRes=i).strip() for i in range(m["solute_residues"],res_ids[-1]))
    if dict(remaining)!=m["solvent_and_salt"]:
        raise ValueError(f"solvent inventory differs: {remaining}")

    system = ff.createSystem(model.topology,nonbondedMethod=app.NoCutoff, constraints=None,
                             rigidWater=False,removeCMMotion=False,residueTemplates=residue_templates(model,templates))
    nb = next(f for f in system.getForces() if isinstance(f,NonbondedForce))
    # Compare effective coefficients, including the GLYCAM-specific 1-4 exceptions.
    actual14 = {}
    for i,j,qq,rmin,eps,scee,scnb in params.get14Interactions():
        if i<n and j<n:
            actual14[tuple(sorted((i,j)))] = (qq/scee,rmin/2**(1/6),eps/scnb)
    excluded = {(i,j) for i,neighbors in enumerate(params.getExcludedAtoms()[:n]) for j in neighbors}
    expected_exclusions = set()
    err14 = np.zeros(3)
    errors = []
    counted = 0
    for k in range(nb.getNumExceptions()):
        i,j,qq,sigma,eps = nb.getExceptionParameters(k)
        key = tuple(sorted((i,j)))
        expected_exclusions.add(key)
        want = np.array([qq.value_in_unit(unit.elementary_charge**2),sigma.value_in_unit(unit.nanometer),
                         eps.value_in_unit(unit.kilojoule_per_mole)])
        got = np.array(actual14.pop(key,(0.,0.,0.)))
        diff = np.abs(want-got)
        if max(abs(want[2]),abs(got[2]))<1e-12:
            diff[1] = 0
        err14 = np.maximum(err14,diff)
        if np.any(diff>1.e-6):
            counted += 1
            if len(errors)<6:
                errors.append([int(i+1),int(j+1),want.tolist(),got.tolist()])
    if actual14:
        raise ValueError("Amber added an unrecognized solute special pair")
    if excluded != expected_exclusions:
        raise ValueError("explicit solute exclusion lists differ")
    # Enumerate proper paths in the exported graph and distinguish paths that have
    # no torsion term in the source XML from terms lost during conversion.
    adjacent = [set() for _ in range(n)]
    for i,j in edges:
        adjacent[i].add(j)
        adjacent[j].add(i)
    def canonical(indices):
        return min(indices, indices[::-1])
    paths = {canonical((a,b,c,d)) for b,c in edges for a in adjacent[b]-{c}
             for d in adjacent[c]-{b} if a!=d}
    parmed_proper = set()
    for key in ("DIHEDRALS_INC_HYDROGEN","DIHEDRALS_WITHOUT_HYDROGEN"):
        entries = np.asarray(params._raw_data[key],dtype=int).reshape(-1,5)
        for i,j,k,l,_ in entries:
            if l>=0:
                parmed_proper.add(canonical(tuple(int(abs(x))//3 for x in (i,j,k,l))))
    missing = paths-parmed_proper
    source_force = next(f for f in system.getForces() if isinstance(f,PeriodicTorsionForce))
    active = set()
    for i in range(source_force.getNumTorsions()):
        a,b,c,d,_,_,barrier = source_force.getTorsionParameters(i)
        if abs(barrier.value_in_unit(unit.kilojoule_per_mole))>1.e-12:
            active.add(canonical((a,b,c,d)))
    lost = missing & active
    particle_lj = params.getNonbondTerms()
    lj_error = np.zeros(2)
    for i in range(n):
        _,sig,epsilon = nb.getParticleParameters(i)
        half_rmin,eps = particle_lj[i]
        de = abs(epsilon.value_in_unit(unit.kilojoule_per_mole)-eps)
        ds = abs(sig.value_in_unit(unit.nanometer)-half_rmin*2/2**(1/6)) if eps>1.e-12 else 0.
        lj_error = np.maximum(lj_error,(ds,de))
    refq = np.array([nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(n)])
    charge_error = float(np.max(np.abs(refq-charges[:n])))
    if field_path:
        # Keep complete outer-shell residues within 12 A of the Zn ion. Omit residues
        # intersecting the 2.5 A cap boundary. All site residues and both metals are QM-side.
        small = json.loads((DATA/"results/reduced-dry-crystal.json").read_bytes())
        center = np.array(small["final_xyz_A"])[small["labels"].index("226.ZN")]
        qm = np.array(small["final_xyz_A"])
        excluded = {res_ids[i] for i,r in enumerate(rows) if r["chain"]=="A" and
                    int(r["mature_or_hetero"]) in (96,98,113,121,124,127,163,225,226)}
        displacement = coords-center
        displacement -= np.rint(displacement/box.diagonal())*box.diagonal()
        selected = set(res_ids[np.linalg.norm(displacement,axis=1)<12])-excluded
        idx = np.flatnonzero(np.isin(res_ids,list(selected)))
        image = center+displacement[idx]
        clashes = np.linalg.norm(image[:,None,:]-qm[None,:,:],axis=2).min(axis=1)<2.5
        rejected = np.unique(res_ids[idx[clashes]])
        keep = ~np.isin(res_ids[idx],rejected)
        subset, xyz = idx[keep], image[keep]
        np.savez_compressed(field_path,xyz_A=xyz,charge_e=charges[subset],amber_index=1+subset,
                            residue_index=res_ids[subset],rejected_boundary_residues=rejected,
                            construct=m["construct"],topology_sha256=m["files_sha256"]["system.prmtop"],
                            coordinates_sha256=m["files_sha256"]["system.inpcrd"])
    return {"construct":m["construct"],"files_sha256":m["files_sha256"],"particles":len(coords),
            "solute_atoms":n,"solute_bonds":len(edges),"solvent_and_salt":dict(remaining),"box_nm":m["box_nm"],
            "sequences_verified":sorted(seq),"disulfides":sorted(bridges),"glycosylated_Asn89":glycosidic,
            "max_heavy_coordinate_error_A":coord_error,"net_charge_e":float(charges.sum()),
            "solute_max_charge_error_e":charge_error,"source_exception_count":nb.getNumExceptions(),
            "max_exception_errors_e2_nm_kJ_per_mol":err14.tolist(),"exception_mismatches":counted,
            "first_exception_mismatches":errors,"max_particle_lj_errors_nm_kJ_mol":lj_error.tolist(),
            "proper_paths_without_Amber_term":len(missing),"absent_paths_with_active_source_torsion":len(lost),
            "first_absent_active_atom_indices":[list(path) for path in sorted(lost)[:4]],
            "forcefield_export_screen_pass":bool(counted==0 and not lost and charge_error<1.e-6 and max(lj_error)<1.e-6)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("package",type=Path)
    p.add_argument("--save-field",type=Path)
    args=p.parse_args()
    print(json.dumps(inspect(args.package,args.save_field),indent=2,allow_nan=False))
