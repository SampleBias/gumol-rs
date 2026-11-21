"""Apply three frozen reduced-site models to the matched electrostatic fields."""

import argparse
import json
from pathlib import Path

import numpy as np

from audit_amber_endpoints import digest
from fit_metal_springs import METALS
from fit_sampled_site import SampledSite
from metal_cluster import BOHR_A, DATA
from refit_metal_springs import FORCE_LIMIT, WET_CASES, checked_probe


def evaluate(xml, embedded_dir):
    env = DATA/"environment"
    fit, old, charges = (env/name for name in ("tetramer-fit.json","pbe-transfer.json","reduced-charges.json"))
    fitted = json.loads(fit.read_bytes())
    original = json.loads(old.read_bytes())
    charge_record = json.loads(charges.read_bytes())
    if (any(fitted["input_sha256"][p.name]!=digest(p) for p in (charges,xml/"protein.ff14SB.xml",xml/"tip3p.xml"))
            or fitted["metal_order"]!=list(METALS) or original["metal_order"]!=list(METALS)):
        raise ValueError("mismatched metal or parameter identities")
    q = charge_record["cases"][str(charge_record["weight"])]["charges_e"]
    site = SampledSite(xml,"OD1")
    results = {}
    for name in WET_CASES:
        field = env/(name.removeprefix("wet-")+"-field.npz")
        probe = env/(name+".json")
        embedded = embedded_dir/("field-"+name.removeprefix("wet-")+".json")
        r = json.loads(embedded.read_bytes())
        if (r["case"]!=name or r["vacuum_probe_sha256"]!=digest(probe)
                or original["probe_sha256"][name]!=digest(probe) or r["field_sha256"]!=digest(field)
                or r["metal_order"]!=list(METALS) or (r["charge"],r["unpaired"])!=(2,0)):
            raise ValueError("mismatched embedded force target")
        labels,xyz,(_,vac_gfn) = checked_probe(probe,name)
        with np.load(field,allow_pickle=False) as f:
            separation = (xyz[[labels.index(m) for m in METALS],None,:]-f["xyz_A"])/BOHR_A
            electric = np.einsum("j,ijk,ij->ik",f["charge_e"],separation,np.linalg.norm(separation,axis=2)**-3)
        external = electric*np.array([q[m] for m in METALS])[:,None]
        base, design = site.force_terms(labels,xyz,True)
        angular = (base+design @ fitted["models"]["OD1+angles"]["coefficients"]).reshape(2,3)
        targets = {k:np.array(r[k+"_embedded_force_Eh_per_bohr"]) for k in ("PBE","GFN2")}
        if any(t.shape!=(2,3) or not np.isfinite(t).all() for t in targets.values()):
            raise ValueError("invalid target force")
        def vacuum_prediction(key):
            return np.array(original["models"][key]["held_out"][name+"_PBE"]["predicted_Eh_per_bohr"]).reshape(2,3)
        predictions = {"tetramer_OD1":angular+external,
                       "PBE_corrected_OD1":vacuum_prediction("OD1+angles+response")+external,
                       "corrected_GFN2":targets["GFN2"]+(vacuum_prediction("GFN2+response")-vac_gfn)}
        scores = {}
        for candidate,prediction in predictions.items():
            errors = {k:np.linalg.norm(prediction-target,axis=1).tolist() for k,target in targets.items()}
            scores[candidate] = {"prediction_Eh_per_bohr":prediction.tolist(),"errors_Eh_per_bohr":errors,
                                 "pass":{k:max(v)<FORCE_LIMIT for k,v in errors.items()}}
        results[name] = {"embedded_sha256":digest(embedded),"external_classical_force_Eh_per_bohr":external.tolist(),
                         "models":scores}
    candidates = {}
    for model in ("tetramer_OD1","PBE_corrected_OD1","corrected_GFN2"):
        methods = {method:all(case["models"][model]["pass"][method] for case in results.values())
                   for method in ("PBE","GFN2")}
        candidates[model] = {**methods,"joint":all(methods.values())}
    return {"metal_order":METALS,"force_limit_Eh_per_bohr":FORCE_LIMIT,"cases":results,
            "passes_both_hydrated_geometries":candidates,"input_sha256":{p.name:digest(p) for p in (fit,old,charges)}}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xml",type=Path)
    parser.add_argument("embedded_dir",type=Path)
    args = parser.parse_args()
    print(json.dumps(evaluate(args.xml,args.embedded_dir),indent=2,allow_nan=False))
