"""Fit dry GFN2 configurations with radial and angular site terms and score transfer."""

import argparse
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from audit_spring_feasibility import SpringFamily, old_targets
from fit_metal_springs import METALS
from metal_cluster import BOHR_A, DATA
from refit_metal_springs import CHOICES, CURVATURE_LIMIT, FORCE_LIMIT, WET_CASES, checked_probe, error_per_metal
from sample_metal_forces import sample_key, samples

NEIGHBORS = {"ND1":("CG", "CE1"), "NE2":("CD2", "CE1"), "OD1":("CG",), "OD2":("CG",)}


def angle_terms(labels, xyz, donors):
    points = xyz/BOHR_A
    angles, derivatives, triples = [], [], []
    for metal, donor in donors:
        residue, atom = donor.split(".")
        center = points[labels.index(donor)]
        u = points[labels.index(metal)] - center
        distance = np.linalg.norm(u)
        u /= distance
        for other in NEIGHBORS[atom]:
            neighbor = residue+"."+other
            v = points[labels.index(neighbor)] - center
            v /= np.linalg.norm(v)
            sine = np.linalg.norm(np.cross(u, v))
            if sine < 1.e-8:
                raise ValueError("undefined metal-donor angle derivative")
            cosine = u @ v
            angles.append(np.arctan2(sine, cosine))
            column = np.zeros((2, 3))
            column[METALS.index(metal)] = (cosine*u-v)/(distance*sine)
            derivatives.append(column.ravel())
            triples.append((metal, donor, neighbor))
    return triples, np.array(angles), np.array(derivatives).T


class SampledSite:
    def __init__(self, xml, choice):
        self.spring = SpringFamily(xml, choice)
        self.labels = self.spring.model.labels
        self.triples, self.angles0, _ = angle_terms(self.labels, self.spring.dry, self.spring.donors)
        span = np.deg2rad(15)
        self.bounds = np.column_stack((np.maximum(0., self.angles0-span), np.minimum(np.pi, self.angles0+span)))
        step = .002
        self.angle_hessian = np.zeros((6, 6, self.bounds.size))
        for j in range(6):
            delta = np.zeros_like(self.spring.dry)
            delta[self.spring.metal[j//3], j%3] = step*BOHR_A
            self.angle_hessian[:, j] = (self.angle_design(self.labels, self.spring.dry-delta)
                                        - self.angle_design(self.labels, self.spring.dry+delta))/(2*step)

    def angle_design(self, labels, xyz):
        _, angles, gradient = angle_terms(labels, xyz, self.spring.donors)
        return (gradient[:, :, None]*(self.bounds-angles[:, None])).reshape(6, -1)

    def force_terms(self, labels, xyz, angular):
        base, design = self.spring.force_terms(labels, xyz)
        if angular:
            design = np.column_stack((design, self.angle_design(labels, xyz)))
        return base, design


def checked_samples(family, records, split):
    if records["geometry_sha256"] != family.geometry_sha or records["metal_order"] != list(METALS):
        raise ValueError("sample geometry or metal ordering mismatch")
    for (fraction, xyz), record in zip(samples(family.model, family.dry, split=="training"), records[split], strict=True):
        if record["fraction"] != fraction or record["coords_sha256"] != sample_key(xyz):
            raise ValueError("sampled geometry changed")
        force = np.asarray(record["force_Eh_per_bohr"])
        if force.shape != (2, 3) or not np.isfinite(force).all():
            raise ValueError("invalid sampled reference force")
        yield xyz, force


def physical_terms(site, coefficients, angular):
    result = {"distances":[], "angles":[]}
    pairs = coefficients.reshape(-1, 2)
    count = len(site.spring.donors)
    for (m, d), length, (left, right) in zip(site.spring.donors, site.spring.lengths, pairs[:count], strict=True):
        k = left+right
        result["distances"].append({"atoms":[m,d], "k_Eh_per_bohr2":k,
                                    "equilibrium_A":length*BOHR_A + .5*(right-left)/k if k else None})
    if angular:
        for atoms, bounds, weights in zip(site.triples, site.bounds, pairs[count:], strict=True):
            k = weights.sum()
            result["angles"].append({"atoms":atoms, "k_Eh_per_rad2":k,
                                     "equilibrium_rad":float(bounds @ weights/k) if k else None})
    return result


def fit_configurations(site, choice, angular, configurations):
    from scipy.optimize import lsq_linear

    matrices, targets = [], []
    for xyz, force in configurations:
        base, design = site.force_terms(site.labels, xyz, angular)
        matrices.append(design)
        targets.append(force.ravel()-base)
    hdesign = site.spring.hdesign
    if angular:
        hdesign = np.concatenate((hdesign, site.angle_hessian), axis=2)
    scale = np.sqrt(len(targets))
    design = np.vstack((np.vstack(matrices)/scale, .30*hdesign.reshape(36, -1)))
    target = np.r_[np.concatenate(targets)/scale, .30*(site.spring.hessian-site.spring.hbase).ravel()]
    result = lsq_linear(design, target, bounds=(0., np.inf), tol=1.e-12, max_iter=1000)
    if not result.success:
        raise ValueError(result.message)
    curvature = site.spring.hbase + hdesign @ result.x
    return {
        "choice":choice, "angles":angular, "coefficients":result.x.tolist(),
        "terms":physical_terms(site, result.x, angular),
        "max_training_force_error_Eh_per_bohr":float(max(np.linalg.norm((m @ result.x-y).reshape(2, 3), axis=1).max()
                                                        for m, y in zip(matrices, targets, strict=True))),
        "full_GFN2_relative_curvature_error":float(np.linalg.norm(curvature-site.spring.hessian)
                                                  /np.linalg.norm(site.spring.hessian))}


def fit(xml, sample_file):
    records = json.loads(sample_file.read_bytes())
    paths = (xml/"tip3p.xml", xml/"protein.ff14SB.xml", DATA/"environment/reduced-charges.json")
    fits = {}
    for choice in CHOICES:
        site = SampledSite(xml, choice)
        for angular in (False, True):
            inputs = checked_samples(site.spring, records, "training")
            fits[choice+("+angles" if angular else "")] = fit_configurations(site, choice, angular, inputs)
    return {"input_sha256":{p.name:sha(p.read_bytes()) for p in paths}, "sample_sha256":sha(sample_file.read_bytes()),
            "spring_energy":"0.5*k*(coordinate-equilibrium)^2, additive to unchanged nonbonded interactions",
            "metal_order":METALS, "training_configurations":len(records["training"]), "models":fits}


def score(xml, sample_file, model_file, probe_dir=None):
    records = json.loads(sample_file.read_bytes())
    frozen = json.loads(model_file.read_bytes())
    if frozen["sample_sha256"] != sha(sample_file.read_bytes()):
        raise ValueError("different sample data for training and scoring")
    for path in (xml/"tip3p.xml", xml/"protein.ff14SB.xml", DATA/"environment/reduced-charges.json"):
        if frozen["input_sha256"][path.name] != sha(path.read_bytes()):
            raise ValueError("different force-field inputs for training and scoring")
    cases = list(old_targets())
    if probe_dir is not None:
        for name in WET_CASES:
            labels, xyz, (pbe, gfn) = checked_probe(probe_dir/(name+".json"), name)
            cases.append((name+"_PBE", labels, xyz, pbe))
            if name == "wet-control":
                cases.append((name+"_GFN2", labels, xyz, gfn))
    scores = {}
    for name, model in frozen["models"].items():
        site = SampledSite(xml, model["choice"])
        held = dict()
        unseen = [(f"perturbation_{i+1}", site.labels, xyz, force)
                  for i, (xyz, force) in enumerate(checked_samples(site.spring, records, "holdout"))]
        for label, labels, xyz, force in cases+unseen:
            base, design = site.force_terms(labels, xyz, model["angles"])
            errors = error_per_metal(base+design @ model["coefficients"], force.ravel())
            held[label] = errors.tolist()
        curvature_pass = model["full_GFN2_relative_curvature_error"] < CURVATURE_LIMIT
        scores[name] = {"errors_Eh_per_bohr":held,
                        "all_GFN2_and_curvature_pass":curvature_pass and all(max(e)<FORCE_LIMIT for k,e in held.items() if "PBE" not in k),
                        "all_checks_pass":curvature_pass and all(max(e)<FORCE_LIMIT for e in held.values())}
    return {"frozen_fit_sha256":sha(model_file.read_bytes()), "metal_order":METALS,
            "hydrated_PBE_and_control_included":probe_dir is not None, "models":scores}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for command in ("fit", "score"):
        run = sub.add_parser(command)
        run.add_argument("xml", type=Path)
        run.add_argument("samples", type=Path)
        if command == "score":
            run.add_argument("frozen", type=Path)
            run.add_argument("--probes", type=Path)
    args = parser.parse_args()
    output = fit(args.xml, args.samples) if args.command == "fit" else score(args.xml, args.samples, args.frozen, args.probes)
    print(json.dumps(output, indent=2, allow_nan=False))
