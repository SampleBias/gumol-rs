"""Fit three reduced-site spring models to dry PBE forces and a Zn force response."""

import argparse
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from audit_spring_feasibility import SpringFamily, old_targets
from fit_metal_springs import METALS
from local_metal_response import energy_force, fit_response, local_coordinates
from metal_cluster import BOHR_A, DATA, read_geometry
from probe_pbe_transfer import geometry

CHOICES = ("both", "OD1", "OD2")
WET_CASES = ("wet-reference", "wet-control")
FORCE_LIMIT = .005
CURVATURE_LIMIT = .20


def checked_probe(path, case):
    probe = json.loads(path.read_bytes())
    model, xyz, inputs = geometry(case)
    recorded = np.asarray(probe["coords_A"])
    if (probe["case"] != case or probe["inputs_sha256"] != inputs
            or probe["labels"] != list(model.labels) or probe["metal_order"] != list(METALS)
            or recorded.shape != xyz.shape or not np.allclose(recorded, xyz, rtol=0., atol=1.e-11)
            or (probe["charge"], probe["unpaired"]) != (2, 0)
            or probe["SCF_cycles"] < 1 or not np.isfinite(probe["SCF_energy_Eh"])
            or probe["method"] != "PBE/def2-SVP, def2-universal-jfit, grid level 2"):
        raise ValueError(f"{case} reference has different inputs, coordinates or electronic state")
    forces = [np.array(probe[key]) for key in ("PBE_force_Eh_per_bohr", "GFN2_force_Eh_per_bohr")]
    if any(f.shape != (2, 3) or not np.isfinite(f).all() for f in forces):
        raise ValueError(f"invalid metal forces in {case}")
    if not np.allclose(probe["method_difference_Eh_per_bohr"], np.linalg.norm(forces[0]-forces[1], axis=1),
                       rtol=0., atol=1.e-12):
        raise ValueError("method difference does not match the recorded metal forces")
    return model.labels, recorded, forces


def error_per_metal(prediction, reference):
    return np.linalg.norm((prediction-reference).reshape(2, 3), axis=1)


def calibrated_response(origin, rotation, shifted, shift_rotation, dry_force, shift_force,
                        base0, base1, base_hessian, reference_hessian):
    response = fit_response(origin, shifted, rotation @ (dry_force-base0),
                            shift_rotation @ (shift_force.ravel()-base1))
    _, first = energy_force(response, origin)
    _, second = energy_force(response, shifted)
    hessian = base_hessian + rotation.T @ response["local_hessian_Eh_per_bohr2"] @ rotation
    return {"response":response,
            "dry_PBE_training_errors_Eh_per_bohr":error_per_metal(base0+rotation.T @ first, dry_force).tolist(),
            "displaced_PBE_training_errors_Eh_per_bohr":error_per_metal(base1+shift_rotation.T @ second, shift_force.ravel()).tolist(),
            "full_GFN2_relative_curvature_error":float(np.linalg.norm(hessian-reference_hessian)/np.linalg.norm(reference_hessian))}


def fit(xml, displaced_path, sampled_path):
    from scipy.optimize import lsq_linear
    from fit_sampled_site import SampledSite

    labels, displaced, (shift_force, shift_gfn) = checked_probe(displaced_path, "dry-zinc-displacement")
    dry_model, dry, geometry_hash = read_geometry(DATA/"results/reduced-dry-crystal.json")
    pbe_path = DATA/"results/full-dft-reduced.json"
    pbe = json.loads(pbe_path.read_bytes())
    if dry_model.labels != labels or pbe["input_sha256"] != geometry_hash:
        raise ValueError("different dry training geometries")
    metals = [labels.index(m) for m in METALS]
    dry_force = -np.array(pbe["gradient_Eh_per_bohr"])[metals].ravel()
    displacement = ((displaced-dry)[metals]/BOHR_A).ravel()
    step = np.linalg.norm(displacement)
    direction = displacement/step
    projector = np.eye(6) - np.outer(direction, direction)
    measured = (dry_force-shift_force.ravel())/step
    paths = [DATA/"environment/reduced-charges.json", xml/"protein.ff14SB.xml", xml/"tip3p.xml", pbe_path]
    result = {"dry_geometry_sha256":geometry_hash, "displaced_probe_sha256":sha(displaced_path.read_bytes()),
              "input_sha256":{p.name:sha(p.read_bytes()) for p in paths}, "metal_order":METALS,
              "displacement_bohr":step, "direction_Cu_Zn":direction.tolist(),
              "PBE_secant_Eh_per_bohr2":measured.tolist(), "curvature_weight_bohr":.30, "models":{}}
    shifted_energy = json.loads(displaced_path.read_bytes())["SCF_energy_Eh"]
    delta_energy = shifted_energy-pbe["SCF_energy_Eh"]
    trapezoid = -.5*(dry_force+shift_force.ravel()) @ displacement
    result["PBE_directional_work_Eh"] = {"actual_delta":delta_energy, "trapezoid":trapezoid,
                                         "difference":delta_energy-trapezoid}
    origin_local, rotation = local_coordinates(labels, dry)
    shifted_local, shift_rotation = local_coordinates(labels, displaced)
    observations = (origin_local, rotation, shifted_local, shift_rotation, dry_force, shift_force)
    for choice in CHOICES:
        family = SpringFamily(xml, choice)
        shift_base, shift_design = family.force_terms(labels, displaced)
        dir_base = (family.base-shift_base)/step
        dir_basis = (family.design-shift_design)/step
        projected_basis = np.einsum("ijc,jk->ikc", family.hdesign, projector)
        design = np.vstack((family.design, .30*dir_basis, .30*projected_basis.reshape(36, -1)))
        target = np.r_[dry_force-family.base, .30*(measured-dir_base),
                       .30*((family.hessian-family.hbase) @ projector).ravel()]
        solved = lsq_linear(design, target, bounds=(0., np.inf), tol=1.e-12)
        if not solved.success:
            raise ValueError(solved.message)
        coeff = solved.x
        response = dir_base + dir_basis @ coeff
        fitted_hessian = family.hbase + family.hdesign @ coeff
        springs = []
        for pair, r, (left, right) in zip(family.donors, family.lengths, coeff.reshape(-1, 2), strict=True):
            k = left + right
            springs.append({"metal":pair[0], "donor":pair[1], "k_Eh_per_bohr2":k,
                            "equilibrium_A":r*BOHR_A + .5*(right-left)/k if k else None})
        result["GFN2_Hessian_times_direction_Eh_per_bohr2"] = (family.hessian @ direction).tolist()
        result["models"][choice] = {
            "coefficients":coeff.tolist(), "springs":springs,
            "dry_PBE_training_errors_Eh_per_bohr":error_per_metal(family.base + family.design @ coeff, dry_force).tolist(),
            "displaced_PBE_training_errors_Eh_per_bohr":error_per_metal(shift_base + shift_design @ coeff,
                                                                       shift_force.ravel()).tolist(),
            "secant_errors_Eh_per_bohr2":error_per_metal(response, measured).tolist(),
            "full_GFN2_relative_curvature_error":float(np.linalg.norm(fitted_hessian-family.hessian)
                                                      / np.linalg.norm(family.hessian))}
        result["models"][choice+"+response"] = calibrated_response(
            *observations, family.base + family.design @ coeff, shift_base + shift_design @ coeff,
            fitted_hessian, family.hessian)
    angular = json.loads(sampled_path.read_bytes())
    if any(result["input_sha256"].get(k) != v for k,v in angular["input_sha256"].items()):
        raise ValueError("sampled force field uses different physical inputs")
    result["sampled_angular_fit_sha256"] = sha(sampled_path.read_bytes())
    for choice in CHOICES:
        site = SampledSite(xml, choice)
        coeff = np.array(angular["models"][choice+"+angles"]["coefficients"])
        base0, design0 = site.force_terms(labels, dry, True)
        base1, design1 = site.force_terms(labels, displaced, True)
        basis = np.concatenate((site.spring.hdesign, site.angle_hessian), axis=2)
        hessian = site.spring.hbase + basis @ coeff
        calibrated = calibrated_response(*observations, base0 + design0 @ coeff, base1 + design1 @ coeff,
                                         hessian, site.spring.hessian)
        calibrated["coefficients"] = coeff.tolist()
        result["models"][choice+"+angles+response"] = calibrated
    gfn_path = DATA/"results/large-reduced-dry.json"
    gfn_record = json.loads(gfn_path.read_bytes())
    if gfn_record["small_record_sha256"] != geometry_hash:
        raise ValueError("different dry GFN2 geometry")
    gfn = np.concatenate([gfn_record["small_site_forces_Eh_per_bohr"][m] for m in METALS])
    result["input_sha256"][gfn_path.name] = sha(gfn_path.read_bytes())
    delta_zn = (dry_force-gfn).reshape(2, 3)[METALS.index("226.ZN")]
    zn = dry[labels.index("226.ZN")]
    projections = {}
    for atom in ("127.OD1", "127.OD2", "127.CG"):
        axis = dry[labels.index(atom)]-zn
        projections[atom] = float(delta_zn @ axis/np.linalg.norm(axis))
    result["dry_Zn_PBE_minus_GFN2"] = {"vector_Eh_per_bohr":delta_zn.tolist(),
        "components_toward_Asp_atoms_Eh_per_bohr":projections}
    result["models"]["GFN2+response"] = calibrated_response(
        *observations, gfn, shift_gfn.ravel(), family.hessian, family.hessian)
    return result


def score(xml, frozen_path, probe_dir):
    from fit_sampled_site import SampledSite

    frozen = json.loads(frozen_path.read_bytes())
    for p in (DATA/"environment/reduced-charges.json", xml/"protein.ff14SB.xml", xml/"tip3p.xml"):
        if frozen["input_sha256"][p.name] != sha(p.read_bytes()):
            raise ValueError("different force-field input for scoring")
    cases = [(name, labels, xyz, target, target) for name, labels, xyz, target in old_targets() if name != "dry_PBE"]
    joint_bounds, hashes = {}, {}
    for name in WET_CASES:
        path = probe_dir/(name+".json")
        labels, xyz, (pbe, gfn) = checked_probe(path, name)
        if name == "wet-reference" and not np.allclose(gfn, cases[0][3], atol=1.e-7, rtol=0):
            raise ValueError("GFN2 replay differs from original hydrated holdout")
        cases.append((name+"_PBE", labels, xyz, pbe, gfn))
        if name == "wet-control":
            cases.append((name+"_GFN2", labels, xyz, gfn, gfn))
        joint_bounds[name] = (.5*error_per_metal(pbe, gfn)).tolist()
        hashes[name] = sha(path.read_bytes())
    scores = {}
    for name_model, model in frozen["models"].items():
        choice = name_model.split("+")[0]
        angular = "+angles+" in name_model
        family = SampledSite(xml, choice) if angular else SpringFamily(xml, choice) if choice != "GFN2" else None
        outcomes = {}
        for name, labels, xyz, target, gfn in cases:
            if family is None:
                pred = gfn.ravel()
            elif angular:
                base, design = family.force_terms(labels, xyz, True)
                pred = base + design @ model["coefficients"]
            else:
                base, design = family.force_terms(labels, xyz)
                pred = base + design @ frozen["models"][choice]["coefficients"]
            if "response" in model:
                local, rotation = local_coordinates(labels, xyz)
                _, local_force = energy_force(model["response"], local)
                pred = pred + rotation.T @ local_force
            pred = pred.reshape(2, 3)
            errors = error_per_metal(pred, target)
            outcomes[name] = {"predicted_Eh_per_bohr":pred.tolist(), "reference_Eh_per_bohr":target.tolist(),
                              "errors_Eh_per_bohr":errors.tolist(), "pass":bool(max(errors) < FORCE_LIMIT)}
        scores[name_model] = {"held_out":outcomes,
                          "hydrated_PBE_force_pass":all(outcomes[name+"_PBE"]["pass"] for name in WET_CASES),
                          "dry_PBE_force_pass":max(model["dry_PBE_training_errors_Eh_per_bohr"]) < FORCE_LIMIT,
                          "combined_screen_pass":all(v["pass"] for v in outcomes.values())
                              and max(model["dry_PBE_training_errors_Eh_per_bohr"]) < FORCE_LIMIT
                              and max(model["displaced_PBE_training_errors_Eh_per_bohr"]) < FORCE_LIMIT
                              and model["full_GFN2_relative_curvature_error"] < CURVATURE_LIMIT}
    return {"frozen_fit_sha256":sha(frozen_path.read_bytes()), "probe_sha256":hashes, "metal_order":METALS,
            "force_limit_Eh_per_bohr":FORCE_LIMIT, "curvature_limit":CURVATURE_LIMIT,
            "joint_method_lower_bounds_Eh_per_bohr":joint_bounds, "models":scores}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    train = sub.add_parser("fit")
    train.add_argument("xml", type=Path)
    train.add_argument("dry_displacement", type=Path)
    train.add_argument("--sampled", type=Path, default=DATA/"environment/sampled-fits.json")
    test = sub.add_parser("score")
    test.add_argument("xml", type=Path)
    test.add_argument("frozen", type=Path)
    test.add_argument("probes", type=Path)
    args = parser.parse_args()
    result = fit(args.xml, args.dry_displacement, args.sampled) if args.command == "fit" else score(args.xml, args.frozen, args.probes)
    print(json.dumps(result, indent=2, allow_nan=False))
