"""Bound the best possible force error of the original SOD3 distance-spring families."""

import argparse
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from fit_metal_springs import DONORS, METALS, atom_parameters, columns, nonbonded
from metal_cluster import BOHR_A, DATA, read_geometry


class SpringFamily:
    def __init__(self, xml, choice):
        if choice not in ("both", "OD1", "OD2"):
            raise ValueError("unknown Asp127 attachment")
        self.model, self.dry, self.geometry_sha = read_geometry(DATA/"results/reduced-dry-crystal.json")
        charges = json.loads((DATA/"environment/reduced-charges.json").read_bytes())
        if (charges["geometry_sha256"] != self.geometry_sha
                or charges["ff14SB_xml_sha256"] != sha((xml/"protein.ff14SB.xml").read_bytes())):
            raise ValueError("inconsistent charge, topology or geometry reference")
        self.charges = charges["cases"][str(charges["weight"])]["charges_e"]
        self.xml = xml
        self.params_by_labels = {}
        self.donors = [(m,l) for m,l in DONORS if not l.startswith("127.") or choice=="both" or l=="127."+choice]
        labels = self.model.labels
        self.lengths = [np.linalg.norm(self.dry[labels.index(m)] - self.dry[labels.index(l)])/BOHR_A
                        for m,l in self.donors]
        self.metal = [labels.index(m) for m in METALS]
        self.base, self.design = self.force_terms(labels, self.dry)
        hessian = json.loads((DATA/"results/reduced-dry-crystal.json").read_bytes())
        self.hessian = np.array(hessian["metal_partial_hessian_Eh_per_bohr2"])
        self.hbase = np.empty((6,6))
        self.hdesign = np.empty((6,6,len(self.lengths)*2))
        step = .002
        for j in range(6):
            delta = np.zeros_like(self.dry)
            delta[self.metal[j//3],j%3] = step*BOHR_A
            minus, cm = self.force_terms(labels, self.dry-delta)
            plus, cp = self.force_terms(labels, self.dry+delta)
            self.hbase[:,j] = (minus-plus)/(2*step)
            self.hdesign[:,j] = (cm-cp)/(2*step)

    def force_terms(self, labels, xyz):
        p = np.asarray(xyz)/BOHR_A
        key = tuple(labels)
        if key not in self.params_by_labels:
            self.params_by_labels[key] = atom_parameters(labels, self.charges, self.xml)
        base = nonbonded(p, [labels.index(m) for m in METALS], self.params_by_labels[key])
        return base, columns(p,labels,self.donors,self.lengths)


def old_targets():
    dry, xyz, dry_hash = read_geometry(DATA/"results/reduced-dry-crystal.json")
    pbe = json.loads((DATA/"results/full-dft-reduced.json").read_bytes())
    wet, water_xyz, wet_hash = read_geometry(DATA/"results/reduced-wet-crystal.json")
    xtb = json.loads((DATA/"results/large-reduced-wet.json").read_bytes())
    if pbe["input_sha256"] != dry_hash or xtb["small_record_sha256"] != wet_hash:
        raise ValueError("quantum targets do not match the templates")
    yield "dry_PBE", dry.labels, xyz, -np.array(pbe["gradient_Eh_per_bohr"])[[dry.labels.index(m) for m in METALS]]
    yield "wet_GFN2", wet.labels, water_xyz, np.array([xtb["small_site_forces_Eh_per_bohr"][m] for m in METALS])
    exports = json.loads((DATA/"environment/exported-site-forces.json").read_bytes())
    if (list(dry.labels) != exports["labels"] or list(METALS) != exports["metal_order"]
            or sha((DATA/"environment/reduced-charges.json").read_bytes()) != exports["charge_fit_sha256"]):
        raise ValueError("exported first-shell ordering differs")
    for name, case in exports["cases"].items():
        yield name, dry.labels, np.array(case["coords_A"]), np.array(case["GFN2_force_Eh_per_bohr"])


def component_bound(family, cases, metals=METALS, certify=False):
    from scipy.optimize import linprog

    rows, offsets, components = [], [], []
    for name, labels, xyz, target in cases:
        base, design = family.force_terms(labels, xyz)
        for metal in metals:
            i = METALS.index(metal)
            rows.extend(design[3*i:3*i+3])
            offsets.extend(target[i]-base[3*i:3*i+3])
            components.extend(f"{name}/{metal}/{axis}" for axis in "xyz")
    design, target = np.asarray(rows), np.asarray(offsets)
    # Every component must meet the vector-norm limit. Dropping the curvature
    # constraint enlarges the feasible set, so failure here rules out the full model.
    signed = np.vstack((design,-design))
    rhs = np.r_[target,-target]
    matrix = np.column_stack((signed,-np.ones(len(rhs))))
    cost = np.r_[np.zeros(design.shape[1]),1.]
    result = linprog(cost,A_ub=matrix,b_ub=rhs,bounds=(0,None),method="highs",
                     options={"primal_feasibility_tolerance":1.e-10,"dual_feasibility_tolerance":1.e-10})
    if not result.success:
        raise ValueError(result.message)
    weights = -result.ineqlin.marginals
    if certify:
        # Keep the published certificate inside the dual feasible region. On an
        # unbounded spring coefficient even a tiny negative dual slack matters.
        from fractions import Fraction

        active_columns = np.any(signed != 0., axis=0)
        dual_matrix = np.vstack((-signed[:, active_columns].T, np.ones(len(rhs))))
        dual_rhs = np.r_[np.full(active_columns.sum(), -1.e-9), 1.-1.e-9]
        strict = linprog(rhs, A_ub=dual_matrix, b_ub=dual_rhs, bounds=(0, None), method="highs",
                         options={"primal_feasibility_tolerance":1.e-10,"dual_feasibility_tolerance":1.e-10})
        if not strict.success:
            raise ValueError(strict.message)
        weights = strict.x
        exact = [Fraction(float(w)) for w in weights]
        if min(exact)<0 or sum(exact)>1:
            raise ValueError("dual weights exceed allowed mass")
        if any(sum(w*Fraction(float(a)) for w,a in zip(exact,col) if w) < 0 for col in signed.T):
            raise ValueError("infeasible dual coefficient")
        exact_bound = -sum(w*Fraction(float(b)) for w,b in zip(exact,rhs) if w)
        bound = float(exact_bound)
    else:
        bound = float(-weights@rhs)
    active = [{"component":components[i%len(components)],"sign":1 if i<len(components) else -1,
               "weight":float(value)} for i,value in enumerate(weights) if value>0.]
    return {"component_lower_bound_Eh_per_bohr":bound,
            "strict_certificate_checked_with_rational_arithmetic":certify,
            "max_dual_constraint_violation":float(max(0.,-min(cost+weights@matrix))),
            "primal_dual_gap":float(abs(result.fun+weights@rhs)),
            "dual_certificate":active}


def metal_energy(points, labels, params, springs):
    """Scalar energy of all terms involving a metal, with every pair counted once."""
    charges, sigmas, epsilons = params
    metal = [labels.index(m) for m in METALS]
    energy = 0.
    for first in range(len(points)):
        second = np.arange(first + 1, len(points))
        if first not in metal:
            second = second[np.isin(second, metal)]
        distances = np.linalg.norm(points[first] - points[second], axis=1)
        s6 = ((sigmas[first] + sigmas[second]) / (2*distances))**6
        energy += np.sum(charges[first]*charges[second]/distances
                         + 4*np.sqrt(epsilons[first]*epsilons[second])*(s6*s6-s6))
    for spring in springs:
        if spring["k_Eh_per_bohr2"]:
            i, j = (labels.index(spring[key]) for key in ("metal", "donor"))
            extension = np.linalg.norm(points[i] - points[j]) - spring["equilibrium_A"]/BOHR_A
            energy += .5*spring["k_Eh_per_bohr2"]*extension**2
    return energy


def finite_difference_check(family, cases, choice):
    raw = (DATA/"environment"/f"reduced-springs-{choice}.json").read_bytes()
    fit = json.loads(raw)
    exported = json.loads((DATA/"environment/exported-site-forces.json").read_bytes())
    if exported["spring_file_sha256"][choice] != sha(raw):
        raise ValueError("force predictions refer to different springs")
    errors = {}
    step = 1.e-5  # bohr
    for name, labels, xyz, _ in cases:
        if name == "dry_PBE" or name == "wet_GFN2":
            previous = fit["forces"][name+"_holdout"]
        else:
            previous = exported["cases"][name]["models"][choice]
        expected = np.asarray(previous["predicted_Eh_per_bohr"])
        metal = [labels.index(m) for m in METALS]
        points = xyz/BOHR_A
        params = atom_parameters(labels, family.charges, family.xml)
        force = np.empty((2, 3))
        for i, atom in enumerate(metal):
            for dim in range(3):
                delta = np.zeros_like(points)
                delta[atom, dim] = step
                minus = metal_energy(points-delta, labels, params, fit["springs"])
                plus = metal_energy(points+delta, labels, params, fit["springs"])
                force[i, dim] = (minus-plus)/(2*step)
        errors[name] = float(np.max(np.abs(force-expected)))
    return {"energy_difference_step_bohr":step, "max_component_errors_Eh_per_bohr":errors}


def audit(xml):
    cases = list(old_targets())
    output = {}
    for choice in ("both","OD1","OD2"):
        family = SpringFamily(xml,choice)
        output[choice] = {
            "finite_difference":finite_difference_check(family, cases, choice),
            "all_original_force_checks":component_bound(family,cases,certify=True),
            "dry_PBE_and_wet_GFN2_Zn":component_bound(family,cases[:2],("226.ZN",)),
            "all_original_Cu":component_bound(family,cases,("225.CU",)),
            "GFN2_only":component_bound(family,cases[1:]),
        }
    return output


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("amber14_xml",type=Path)
    args=p.parse_args()
    print(json.dumps(audit(args.amber14_xml),indent=2,allow_nan=False))
