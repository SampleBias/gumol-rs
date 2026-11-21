"""Fit reduced OD1 on perturbed tetramer sites and test a frozen model on unseen perturbations."""

import argparse
from importlib.metadata import version
import json
from pathlib import Path

import numpy as np

from audit_amber_endpoints import digest
from audit_sequence_panel import PANEL
from check_tetramer_metals import package_sites
from fit_metal_springs import METALS
from fit_sampled_site import SampledSite, checked_samples, fit_configurations, score
from metal_cluster import BOHR_A, DATA
from refit_metal_springs import FORCE_LIMIT, WET_CASES, checked_probe
from relax_metal_cluster import ElectronicModel
from sample_metal_forces import sample_key


ENV = DATA/"environment"
ORIGINAL = ENV/"sampled-gfn2-forces.json"


def perturbed_sites(centers, model, seed, count):
    rng = np.random.default_rng(seed)
    residues = np.array([a.split(".")[0] for a in model.labels])
    indices = [model.labels.index(m) for m in METALS]
    for chain in "ABCD":
        for i in range(count):
            xyz = centers[chain].copy()
            for group in dict.fromkeys(residues):
                width = .015 if group in ("225","226") else .020
                xyz[residues==group] += rng.normal(0.,width,3)
            method = ElectronicModel(model.elements,xyz,2,0)
            _, gradient = method.evaluate(xyz/BOHR_A)
            yield f"{chain}-{i+1}",xyz,-gradient[indices]


def fit(packages, xml):
    site = SampledSite(xml,"OD1")
    construct = "SOD3_reference"
    manifest, centers = package_sites(packages/construct,site.spring.model)
    old = json.loads(ORIGINAL.read_bytes())
    training = list(checked_samples(site.spring,old,"training"))
    occupied = {sample_key(xyz) for xyz,_ in training}
    excluded = {sample_key(xyz) for xyz,_ in checked_samples(site.spring,old,"holdout")}
    extra = {}
    for name,xyz,gfn in perturbed_sites(centers,site.spring.model,46187,8):
        key = sample_key(xyz)
        if key in occupied or key in excluded:
            raise ValueError("overlapping training or holdout geometry")
        occupied.add(key)
        extra[name] = {"coords_sha256":key,"GFN2_force_Eh_per_bohr":gfn.tolist()}
        training.append((xyz,gfn))
    params = (xml/"tip3p.xml",xml/"protein.ff14SB.xml",ENV/"reduced-charges.json")
    return {"sample_sha256":digest(ORIGINAL),"input_sha256":{p.name:digest(p) for p in params},
            "construct":construct,"files_sha256":manifest["files_sha256"],"perturbation_seed":46187,
            "electronic_method":"GFN2-xTB, charge +2, singlet","tblite":version("tblite"),
            "metal_order":METALS,"training_configurations":len(training),"extra_training":extra,
            "models":{"OD1+angles":fit_configurations(site,"OD1",True,training)}}


def verify(packages, xml, frozen):
    fit_record = json.loads(frozen.read_bytes())
    result = score(xml,ORIGINAL,frozen,ENV)
    model = fit_record["models"]["OD1+angles"]
    site = SampledSite(xml,"OD1")
    trained = {r["coords_sha256"] for r in fit_record["extra_training"].values()}
    trained.update(r["coords_sha256"] for r in json.loads(ORIGINAL.read_bytes())["training"])
    if len(trained)!=fit_record["training_configurations"] or fit_record["metal_order"]!=list(METALS):
        raise ValueError("wrong training identities")

    def measure(xyz, gfn):
        key = sample_key(xyz)
        if key in trained:
            raise ValueError("scoring geometry in training set")
        base, design = site.force_terms(site.labels,xyz,True)
        predicted = (base+design @ model["coefficients"]).reshape(2,3)
        errors = np.linalg.norm(predicted-gfn,axis=1)
        return {"coords_sha256":key,"GFN2_force_Eh_per_bohr":gfn.tolist(),
                "predicted_Eh_per_bohr":predicted.tolist(),"errors_Eh_per_bohr":errors.tolist(),
                "pass":bool(np.max(errors)<FORCE_LIMIT)}

    prior = ENV/"tetramer-transfer.json"
    baseline = json.loads(prior.read_bytes())
    if baseline["metal_order"]!=list(METALS):
        raise ValueError("baseline metal order differs")
    sites, held = {}, {}
    for name in PANEL:
        manifest, centers = package_sites(packages/name,site.spring.model)
        record = baseline["cases"][name]
        if manifest["files_sha256"]!=record["files_sha256"]:
            raise ValueError("baseline package identity differs")
        sites[name] = {}
        for chain,xyz in centers.items():
            ref = record["chains"][chain]
            if ref["coords_sha256"]!=sample_key(xyz):
                raise ValueError("exported geometry differs")
            sites[name][chain] = measure(xyz,np.asarray(ref["GFN2_force_Eh_per_bohr"]))
        if name=="SOD3_R213G_mature":
            for key,xyz,gfn in perturbed_sites(centers,site.spring.model,82937,3):
                held[key] = measure(xyz,gfn)
    gfn_pass = (result["models"]["OD1+angles"]["all_GFN2_and_curvature_pass"]
                and all(s["pass"] for box in sites.values() for s in box.values())
                and all(s["pass"] for s in held.values()))
    bounds = {}
    for name in WET_CASES:
        _, _, (pbe,gfn) = checked_probe(ENV/(name+".json"),name)
        bounds[name] = (.5*np.linalg.norm(pbe-gfn,axis=1)).tolist()
    feasible = all(max(v)<FORCE_LIMIT for v in bounds.values())
    return {**result,"baseline_sha256":digest(prior),"force_limit_Eh_per_bohr":FORCE_LIMIT,
            "holdout_seed":82937,"exports":sites,"new_R213G_perturbations":held,
            "GFN2_transfer_and_curvature_pass":gfn_pass,"joint_vacuum_bounds_Eh_per_bohr":bounds,
            "reduced_force_and_curvature_screen_pass":gfn_pass and feasible
                and result["models"]["OD1+angles"]["all_checks_pass"]}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command",required=True)
    for cmd in ("fit","score"):
        p = sub.add_parser(cmd)
        p.add_argument("packages",type=Path)
        p.add_argument("xml",type=Path)
        if cmd=="score":
            p.add_argument("frozen",type=Path)
    args = parser.parse_args()
    out = fit(args.packages,args.xml) if args.command=="fit" else verify(args.packages,args.xml,args.frozen)
    print(json.dumps(out,indent=2,allow_nan=False))
