#!/usr/bin/env python3
"""Fit additive reduced-state metal distance springs and test transfer to held-out forces."""

import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from audit_sequence_panel import sha
from build_solvated_panel import COPPER, HISTIDINES
from fit_site_charges import CAP
from metal_cluster import BOHR_A, DATA, read_geometry

METALS = ("225.CU","226.ZN")
DONORS = (("225.CU","96.ND1"),("225.CU","98.NE2"),("225.CU","163.NE2"),
          ("226.ZN","113.ND1"),("226.ZN","121.ND1"),("226.ZN","124.ND1"),
          ("226.ZN","127.OD1"),("226.ZN","127.OD2"))
KJ_PER_HARTREE = 2625.49963948


def atom_parameters(labels, fitted, xml_dir):
    roots = [ET.parse(xml_dir/name).getroot() for name in ("protein.ff14SB.xml","tip3p.xml")]
    roots.append(ET.fromstring(COPPER))
    types = {a.get("type"):a for r in roots for a in r.findall("NonbondedForce/Atom")}
    templates = {r.get("name"):{a.get("name"):a for a in r.findall("Atom")}
                 for root in roots for r in root.findall("Residues/Residue")}
    charge, sigma, epsilon = [], [], []
    for label in labels:
        pos,atom = label.split(".")
        residue = {127:"ASP",225:"CU1",226:"ZN",2128:"HOH",**HISTIDINES}[int(pos)]
        if atom in CAP and residue!="HOH":
            kind = "protein-CT" if atom=="CH3" else "protein-HC"
        else:
            kind = templates[residue][atom].get("type")
        charge.append(float(templates[residue][atom].get("charge")) if residue=="HOH" else fitted[label])
        sigma.append(float(types[kind].get("sigma"))*10/BOHR_A)
        epsilon.append(float(types[kind].get("epsilon"))/KJ_PER_HARTREE)
    return np.array(charge), np.array(sigma), np.array(epsilon)


def nonbonded(points, metal_ids, params):
    charges, sigmas, eps = params
    out = []
    for i in metal_ids:
        idx = np.arange(len(points))!=i
        displ = points[i]-points[idx]
        r = np.linalg.norm(displ,axis=1)
        ratio6 = ((sigmas[i]+sigmas[idx])/(2*r))**6
        mag = charges[i]*charges[idx]/r**2 + 24*np.sqrt(eps[i]*eps[idx])/r*(2*ratio6**2-ratio6)
        out.extend(np.sum(displ*(mag/r)[:,None],axis=0))
    return np.array(out)


def columns(points, labels, donors, ref_lengths):
    cols = np.zeros((6,2*len(donors)))
    for j,(m,a) in enumerate(donors):
        row = 3*METALS.index(m)
        v = points[labels.index(m)]-points[labels.index(a)]
        r = np.linalg.norm(v)
        # Two nonnegative springs bound the fitted equilibrium within 0.5 A.
        for k,delta in enumerate((-.5/BOHR_A,.5/BOHR_A)):
            cols[row:row+3,2*j+k] = (ref_lengths[j]+delta-r)*v/r
    return cols


def fit_and_test(charge_file, xml_dir, aspartate="both"):
    from scipy.optimize import lsq_linear

    charge_record = json.loads(charge_file.read_bytes())
    fitted = charge_record["cases"][str(charge_record["weight"])]["charges_e"]
    model, xyz, dry_sha = read_geometry(DATA/"results/reduced-dry-crystal.json")
    if dry_sha!=charge_record["geometry_sha256"]:
        raise ValueError("charges fitted to mismatched coordinates")
    labels = model.labels
    metal = [labels.index(k) for k in METALS]
    q = xyz/BOHR_A
    donors = [pair for pair in DONORS if not pair[1].startswith("127.")
              or aspartate == "both" or pair[1] == f"127.{aspartate}"]
    ref_lengths = np.array([np.linalg.norm(q[labels.index(m)]-q[labels.index(a)]) for m,a in donors])
    params = atom_parameters(labels,fitted,xml_dir)
    dry = json.loads((DATA/"results/reduced-dry-crystal.json").read_bytes())
    hessian = np.array(dry["metal_partial_hessian_Eh_per_bohr2"])
    small = json.loads((DATA/"results/large-reduced-dry.json").read_bytes())
    force = np.concatenate([small["small_site_forces_Eh_per_bohr"][m] for m in METALS])
    if small["small_record_sha256"]!=dry_sha:
        raise ValueError("QM forces and Hessian belong to different structures")
    block = np.empty((6,6))
    basis = np.empty((6,6,2*len(donors)))
    step = .002
    for j in range(6):
        dx = np.zeros_like(q)
        dx[metal[j//3],j%3] = step
        block[:,j] = (nonbonded(q-dx,metal,params)-nonbonded(q+dx,metal,params))/(2*step)
        basis[:,j] = (columns(q-dx,labels,donors,ref_lengths)-columns(q+dx,labels,donors,ref_lengths))/(2*step)
    # One 0.3 bohr displacement weights each gradient derivative in the force objective.
    dry_columns = columns(q,labels,donors,ref_lengths)
    matrix = np.vstack([dry_columns,.3*basis.reshape(36,-1)])
    y = np.r_[force-nonbonded(q,metal,params),.3*(hessian-block).ravel()]
    solved = lsq_linear(matrix,y,bounds=(0.,np.inf),tol=1.e-12)
    if not solved.success:
        raise ValueError(solved.message)
    coeff = solved.x
    spring_h = basis @ coeff
    dry_pred = nonbonded(q,metal,params) + dry_columns @ coeff
    dry_err = np.linalg.norm(block+spring_h-hessian)/np.linalg.norm(hessian)
    held = {}
    wet, wet_xyz, wet_hash = read_geometry(DATA/"results/reduced-wet-crystal.json")
    wr = json.loads((DATA/"results/large-reduced-wet.json").read_bytes())
    if wr["small_record_sha256"]!=wet_hash:
        raise ValueError("mismatched wet holdout")
    wet_coords = wet_xyz/BOHR_A
    wet_base = nonbonded(wet_coords,[wet.labels.index(k) for k in METALS],atom_parameters(wet.labels,fitted,xml_dir))
    full = json.loads((DATA/"results/full-dft-reduced.json").read_bytes())
    if full["input_sha256"]!=dry_sha:
        raise ValueError("mismatched dry PBE holdout")
    for label, pred, target in [
        ("dry_GFN2_training",dry_pred,force),
        ("wet_GFN2_holdout",wet_base+columns(wet_coords,wet.labels,donors,ref_lengths)@coeff,
         np.concatenate([wr["small_site_forces_Eh_per_bohr"][m] for m in METALS])),
        ("dry_PBE_holdout",dry_pred,-np.array(full["gradient_Eh_per_bohr"])[metal].ravel())]:
        delta = (pred-target).reshape(2,3)
        held[label] = {"target_Eh_per_bohr":target.reshape(2,3).tolist(),"predicted_Eh_per_bohr":pred.reshape(2,3).tolist(),
                       "metal_vector_errors_Eh_per_bohr":np.linalg.norm(delta,axis=1).tolist()}
    springs = []
    for (m,a), r, (left,right) in zip(donors,ref_lengths,coeff.reshape(-1,2),strict=True):
        k = left+right
        springs.append({"metal":m,"donor":a,"k_Eh_per_bohr2":k,"equilibrium_A":r*BOHR_A+.5*(right-left)/k if k>0 else None})
    return {"charge_fit_sha256":sha(charge_file.read_bytes()),"dry_sha256":dry_sha,"wet_sha256":wet_hash,
            "force_reference_sha256":{name:sha((DATA/"results"/name).read_bytes()) for name in
                                     ("large-reduced-dry.json","large-reduced-wet.json","full-dft-reduced.json")},
            "aspartate_donors":aspartate,"metal_order":METALS,
            "interaction":"additive distances; base nonbonded interactions preserved, no additional exclusions",
            "spring_convention":"0.5*k*(r-r0)^2","springs":springs,"relative_dry_metal_hessian_error":float(dry_err),
            "base_relative_hessian_error":float(np.linalg.norm(block-hessian)/np.linalg.norm(hessian)),
            "forces":held,"transfer_screen_pass":bool(dry_err<.20 and all(max(v["metal_vector_errors_Eh_per_bohr"])<.005
                    for k,v in held.items() if "holdout" in k))}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("charge_fit",type=Path)
    p.add_argument("amber14_xml_directory",type=Path)
    p.add_argument("--aspartate", choices=("both","OD1","OD2"), default="both",
                   help="Asp127 oxygen(s) with an additive Zn distance spring")
    args=p.parse_args()
    print(json.dumps(fit_and_test(args.charge_fit,args.amber14_xml_directory,args.aspartate),indent=2,allow_nan=False))
