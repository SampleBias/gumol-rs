"""Compare the three frozen angular models with GFN2 at all four sites in each export."""

import argparse
import csv
from importlib.metadata import version
import json
from pathlib import Path

import numpy as np

from audit_amber_endpoints import coordinate_prefix, digest
from audit_sequence_panel import PANEL, sha
from fit_metal_springs import METALS
from fit_sampled_site import SampledSite
from metal_cluster import BOHR_A, DATA, prepare
from relax_metal_cluster import ElectronicModel
from sample_metal_forces import sample_key


def cap_frame(ca, cb, cg):
    axis = cb-ca
    normal = np.cross(axis,cg-ca)
    if min(np.linalg.norm(axis), np.linalg.norm(normal)) < 1.e-8:
        raise ValueError("degenerate methyl-cap frame")
    axis = axis/np.linalg.norm(axis)
    normal = normal/np.linalg.norm(normal)
    return np.stack((axis,np.cross(normal,axis),normal))


def site_geometry(model, chain, atoms, xyz):
    coords = np.empty_like(model.coords)
    cap_h = ("H1","H2","H3")
    for i, label in enumerate(model.labels):
        pos, atom = label.split(".")
        if atom not in cap_h:
            coords[i] = xyz[atoms[chain,pos,"CA" if atom=="CH3" else atom]]
    for i, label in enumerate(model.labels):
        pos, atom = label.split(".")
        if atom!="CH3":
            continue
        ids = [model.labels.index(pos+"."+a) for a in ("CH3","CB","CG")]
        original = cap_frame(*model.coords[ids])
        current = cap_frame(*coords[ids])
        hs = [model.labels.index(pos+"."+a) for a in cap_h]
        coords[hs] = (model.coords[hs]-model.coords[i]) @ original.T @ current + coords[i]
    return coords


def package_sites(package, model):
    manifest = json.loads((package/"build.json").read_bytes())
    for f in ("system.inpcrd","system.prmtop","solute-atoms.tsv"):
        if digest(package/f)!=manifest["files_sha256"][f]:
            raise ValueError("package checksum differs")
    with (package/"solute-atoms.tsv").open() as stream:
        atoms = {(r["chain"],r["mature_or_hetero"],r["atom"]):int(r["amber_index"])-1
                 for r in csv.DictReader(stream,delimiter="\t")}
    xyz = coordinate_prefix(package/"system.inpcrd", manifest["particles"], max(atoms.values())+1)
    return manifest, {c:site_geometry(model,c,atoms,xyz) for c in "ABCD"}


def evaluate(packages, xml):
    fit_path = DATA/"environment/sampled-fits.json"
    fit = json.loads(fit_path.read_bytes())
    for p in (DATA/"environment/reduced-charges.json",xml/"tip3p.xml",xml/"protein.ff14SB.xml"):
        if fit["input_sha256"][p.name]!=digest(p):
            raise ValueError("site parameters differ from fitted inputs")
    original = json.loads((DATA/"environment/exported-site-forces.json").read_bytes())
    model = prepare("reduced")
    sites = {c:SampledSite(xml,c) for c in ("both","OD1","OD2")}
    indices = [model.labels.index(m) for m in METALS]
    record = {}
    for name in PANEL:
        package = packages/name
        manifest, coordinates = package_sites(package, model)
        chains = {}
        for chain,coords in coordinates.items():
            electronic = ElectronicModel(model.elements,coords,2,0)
            _, grad = electronic.evaluate(coords/BOHR_A)
            gfn = -grad[indices]
            if chain=="A":
                earlier = original["cases"][name]
                if (not np.allclose(earlier["coords_A"],coords,rtol=0,atol=1.e-7)
                        or not np.allclose(earlier["GFN2_force_Eh_per_bohr"],gfn,rtol=0,atol=1.e-7)):
                    raise ValueError("original chain A forces or coordinates did not reproduce")
            errors = {}
            for choice, site in sites.items():
                base, design = site.force_terms(model.labels,coords,True)
                predicted = (base + design @ fit["models"][choice+"+angles"]["coefficients"]).reshape(2,3)
                errors[choice] = np.linalg.norm(predicted-gfn,axis=1).tolist()
            chains[chain] = {"coords_sha256":sample_key(coords),"GFN2_force_Eh_per_bohr":gfn.tolist(),
                             "metal_vector_errors_Eh_per_bohr":errors}
        record[name] = {"files_sha256":manifest["files_sha256"],"chains":chains}
    return {"fit_sha256":sha(fit_path.read_bytes()),"tblite":version("tblite"),"metal_order":METALS,
            "force_limit_Eh_per_bohr":.005,"cases":record}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packages",type=Path)
    parser.add_argument("xml",type=Path)
    args=parser.parse_args()
    print(json.dumps(evaluate(args.packages,args.xml),indent=2,allow_nan=False))
