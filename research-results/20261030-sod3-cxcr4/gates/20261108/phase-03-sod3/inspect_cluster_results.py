#!/usr/bin/env python3
"""Audit the small-cluster coordinates, compare SOD3 reference distances and group matched trials."""

import argparse
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import PINS as SOURCE_PINS, sha
from check_large_cluster import LARGE_SHA, embed
from check_zinc_dft import zinc_subsite
from compare_qmmm_geometry import PDF_SHA, shell
from free_cluster_hessian import characterize, signed_wavenumbers
from metal_cluster import DATA, PINS, STATES, STARTS, read_geometry

QM_STATE = {"oxidized": "oxidized_bridged", "reduced": "reduced_protonated"}


def hydrogen_changes(cluster, final):
    heavy = np.flatnonzero([s in ("C", "N", "O") for s in cluster.elements])
    changes = []
    for i, s in enumerate(cluster.elements):
        if s != "H":
            continue
        def nearest(p):
            ds = np.linalg.norm(p[heavy] - p[i], axis=1)
            j = np.argmin(ds)
            return cluster.labels[heavy[j]], float(ds[j])
        before, initial_distance = nearest(cluster.coords)
        after, distance = nearest(final)
        if initial_distance > 1.3:
            raise ValueError(f"unexpected starting X–H distance for {cluster.labels[i]}")
        if before != after or distance > 1.3:
            changes.append({"H": cluster.labels[i], "initial_parent": before,
                            "final_nearest": after, "distance_A": distance})
    return changes


def inspect_case(path, state, water, start, literature, bridge):
    c, final, digest = read_geometry(path)
    r = json.loads(path.read_bytes())
    if (c.state, c.water, c.start) != (state, water, start) or r["input_sha256"] != PINS:
        raise ValueError(f"input provenance differs for {path.name}")
    initial, actual = c.distances(c.coords), c.distances(final)
    for expected, recorded in [(initial, r["initial_distances_A"]), (actual, r["final_distances_A"])]:
        if expected.keys() != recorded.keys() or any(abs(v-recorded[k]) > 1.e-9 for k,v in expected.items()):
            raise ValueError(f"inconsistent distances in {path.name}")
    block = np.array(r["metal_partial_hessian_Eh_per_bohr2"])
    if block.shape != (6,6) or not np.isfinite(block).all():
        raise ValueError("invalid metal Hessian block")
    eigen = np.linalg.eigvalsh((block + block.T)/2)
    if not np.allclose(eigen, r["symmetric_metal_block_eigenvalues_Eh_per_bohr2"], rtol=1.e-9, atol=1.e-12):
        raise ValueError("metal-block eigenvalues disagree")
    reference = literature["qmmm"][QM_STATE[state]]
    ref_bridge = bridge["states"][QM_STATE[state]]
    max_grad = r["max_abs_free_gradient_Eh_per_bohr"]
    if not (0 <= max_grad <= 2.e-4 and r["final_energy_Eh"] <= r["initial_energy_Eh"]):
        raise ValueError("unconverged or uphill relaxation")
    oxygen = sorted([actual["226.ZN/127.OD1"], actual["226.ZN/127.OD2"]])
    ref_o = sorted(x["distance_A"] for x in reference["Zn"] if x["element"] == "O")
    metals = shell(list(zip(c.labels, c.elements, final)))
    return {"record_sha256": digest, "atoms": len(c.labels), "iterations": r["iterations"],
            "max_abs_free_gradient_Eh_per_bohr": r["max_abs_free_gradient_Eh_per_bohr"],
            "Cu_Zn_A": actual["225.CU/226.ZN"], "Cu_His113_NE2_A": actual["225.CU/113.NE2"],
            "Zn_Asp127_OD1_OD2_A": [actual["226.ZN/127.OD1"], actual["226.ZN/127.OD2"]],
            "Cu_water_O_A": actual.get("225.CU/2128.O"),
            "Cu_donor_atoms_within_2.6_A": [a["atom"] for a in metals["Cu"]],
            "Zn_donor_atoms_within_2.6_A": [a["atom"] for a in metals["Zn"]],
            "Cu_His113_minus_QMMM_A": actual["225.CU/113.NE2"]-ref_bridge["Cu_to_N213_A"],
            "Cu_water_minus_nearest_QMMM_water_A": actual["225.CU/2128.O"]-ref_bridge["nearest_water"]["Cu"]["distance_A"] if water else None,
            "Cu_Zn_minus_QMMM_A": actual["225.CU/226.ZN"]-reference["Cu_Zn_A"],
            "sorted_Zn_Asp_O_minus_QMMM_A": [a-b for a,b in zip(oxygen, ref_o, strict=True)],
            "hydrogen_parent_changes_or_long_bonds": hydrogen_changes(c, final),
            "metal_block_eigenvalue_range_Eh_per_bohr2": [float(eigen[0]), float(eigen[-1])],
            "metal_block_asymmetry_Eh_per_bohr2": float(np.max(np.abs(block - block.T))),
            "metal_block_step_change_Eh_per_bohr2": r["max_step_change_Eh_per_bohr2"]}


def check_full_hessian(directory, cluster, digest, metal_block):
    stem = f"hessian-{cluster.state}-dry"
    path = directory/f"{stem}.json"
    r = json.loads(path.read_bytes())
    labels = [k for k, free in zip(cluster.labels, cluster.movable) if free]
    file = directory/f"{stem}.npz"
    if (r["parent_sha256"] != digest or r["matrix_file"] != file.name or r["matrix_sha256"] != sha(file.read_bytes())
            or r["free_atom_labels_in_xyz_order"] != labels or r["step_bohr"] != .002
            or (r["state"], r["start"], r["water"]) != (cluster.state, "crystal", False)):
        raise ValueError("unmatched dry Hessian or displaced coordinates")
    with np.load(file, allow_pickle=False) as archive:
        raw = archive["free_cartesian_hessian"]
    if raw.shape != (3*len(labels), 3*len(labels)):
        raise ValueError("unexpected dry Hessian dimensions")
    actual = characterize(raw)
    eig = actual["symmetric_eigenvalues_Eh_per_bohr2"]
    spectrum = signed_wavenumbers(raw,[e for e,free in zip(cluster.elements,cluster.movable) if free])
    if not np.allclose(eig, r["symmetric_eigenvalues_Eh_per_bohr2"], atol=1.e-10, rtol=0):
        raise ValueError("inconsistent dry eigenvalue spectrum")
    metal_axes = [3*labels.index(name) + axis for name in ("225.CU", "226.ZN") for axis in range(3)]
    error = np.max(np.abs(raw[np.ix_(metal_axes,metal_axes)] - metal_block))
    if error > 1.e-7:
        raise ValueError("complete Hessian disagrees with separate metal-only difference")
    replay_path = directory/f"modes-{cluster.state}.json"
    replay = json.loads(replay_path.read_bytes())
    independently_displaced = replay["three_softest_modes"]
    if (replay["parent_sha256"] != digest or replay["matrix_sha256"] != r["matrix_sha256"]
            or replay["step_bohr"] != .008
            or len(independently_displaced) != 3 or not np.allclose(
                [v["eigenvalue_Eh_per_bohr2"] for v in independently_displaced],eig[:3],atol=1.e-10,rtol=0)):
        raise ValueError("inconsistent soft-mode identities")
    replay_curvatures = np.array([v["directional_curvature_Eh_per_bohr2"] for v in independently_displaced])
    if not np.isfinite(replay_curvatures).all():
        raise ValueError("nonfinite soft-mode curvature")
    return {"record_sha256": sha(path.read_bytes()), "free_dimensions": len(eig),
            "signed_constrained_wavenumbers_cm-1": spectrum.tolist(),
            "directional_replay_sha256": sha(replay_path.read_bytes()), "three_softest_modes": independently_displaced,
            "max_directional_replay_difference_Eh_per_bohr2": float(np.max(np.abs(replay_curvatures - eig[:3]))),
            "symmetric_eigenvalue_range_Eh_per_bohr2": [eig[0], eig[-1]],
            "negative_eigenvalues": [v for v in eig if v < 0],
            "max_asymmetry_Eh_per_bohr2": actual["max_asymmetry_Eh_per_bohr2"],
            "error_against_separate_metal_block_Eh_per_bohr2": float(error)}


def check_large(path, cluster, coords, digest):
    r = json.loads(path.read_bytes())
    labels, elements, _, mapping = embed(cluster, coords)
    if (r["small_record_sha256"] != digest or r["large_input_sha256"] != LARGE_SHA
            or r["large_labels"] != labels or r["small_to_large_labels"] != mapping
            or (r["state"], r["water"], r["start"]) != (cluster.state, cluster.water, cluster.start)
            or r["unpaired"] != cluster.unpaired or r["charge"] != 2):
        raise ValueError("large model provenance or mapping mismatch")
    charges = r["GFN2-xTB_atomic_populations_net_charges_e"]
    if len(charges) != len(elements) or not np.isclose(sum(charges), 2, rtol=0, atol=1.e-6):
        raise ValueError("large model populations do not conserve charge")
    copper_spin = {}
    for size in ("small", "large"):
        spin = r[f"{size}_Mulliken_spin_by_residue"]
        if not np.isclose(sum(spin.values()), cluster.unpaired, rtol=0, atol=1.e-6):
            raise ValueError("spin populations do not conserve the input spin")
        copper_spin[size] = spin["225"]
    small = r["small_site_forces_Eh_per_bohr"]
    large = r["large_site_forces_Eh_per_bohr"]
    for atom, delta in r["large_minus_small_force_norms_Eh_per_bohr"].items():
        if not np.isclose(np.linalg.norm(np.array(large[atom]) - small[atom]), delta, atol=1.e-10, rtol=0):
            raise ValueError("inconsistent force difference between cluster sizes")
    radial = {}
    for atom in ("127.OD1", "127.OD2"):
        direction = coords[cluster.labels.index(atom)] - coords[cluster.labels.index("226.ZN")]
        radial[atom] = float(small[atom] @ (direction / np.linalg.norm(direction)))
    return {"record_sha256": sha(path.read_bytes()), "atoms": len(labels), "Cu_Mulliken_spin": copper_spin,
            "small_force_on_O_projected_away_from_Zn_Eh_per_bohr": radial,
            "large_minus_small_force_norms_Eh_per_bohr": r["large_minus_small_force_norms_Eh_per_bohr"]}


def check_dft(path, cluster, coords, digest):
    r = json.loads(path.read_bytes())
    labels, elements, points, charge = zinc_subsite(cluster, coords)
    if (r["parent_sha256"] != digest or labels != r["labels"] or elements != r["elements"]
            or not np.allclose(points, r["xyz_A"], atol=1.e-10, rtol=0)
            or (r["charge"],r["spin"],r["alpha_beta_electrons"]) != (charge,0,[84,84])):
        raise ValueError("DFT subsite geometry, source or electron count mismatch")
    forces = {method: np.array(r[f"{method}_forces_Eh_per_bohr"]) for method in ("PBE","GFN2-xTB")}
    radial = {}
    for name in ("127.OD1","127.OD2"):
        i = labels.index(name)
        direction = points[i] - points[labels.index("226.ZN")]
        direction /= np.linalg.norm(direction)
        radial[name] = {}
        for method, force in forces.items():
            if force.shape != points.shape or not np.isfinite(force).all():
                raise ValueError("invalid subsite forces")
            projection = float(force[i] @ direction)
            if abs(projection-r["force_on_O_projected_away_from_Zn_Eh_per_bohr"][name][method]) > 1.e-10:
                raise ValueError("inconsistent DFT force projection")
            radial[name][method] = projection
    return {"record_sha256": sha(path.read_bytes()), "atoms": len(labels),
            "force_on_O_projected_away_from_Zn_Eh_per_bohr": radial}


def check_full_dft(path, cluster, coords, digest):
    r = json.loads(path.read_bytes())
    if (r["input_sha256"] != digest or (r["state"],r["water"],r["start"]) != ("reduced",False,"crystal")
            or r["alpha_beta_electrons"] != [204,204] or not np.isclose(r["spin_squared"], 0, atol=1.e-8)
            or (r["functional"], r["basis"], r["auxbasis"], r["grid_level"]) != ("pbe,pbe", "def2-svp", "def2-universal-jfit", 2)
            or r["level_shift_Eh"] != 0 or not np.isfinite(r["SCF_energy_Eh"])):
        raise ValueError("full-cluster DFT input or electron sector mismatch")
    g = np.array(r["gradient_Eh_per_bohr"])
    if (g.shape != coords.shape or not np.isfinite(g).all()
            or not np.isclose(np.abs(g[cluster.movable]).max(),r["max_abs_free_gradient_Eh_per_bohr"],rtol=0,atol=1.e-10)):
        raise ValueError("inconsistent full-cluster DFT gradient")
    for name,norm in r["selected_gradient_norms_Eh_per_bohr"].items():
        if abs(np.linalg.norm(g[cluster.labels.index(name)])-norm) > 1.e-10:
            raise ValueError("inconsistent selected-atom DFT gradient")
    radial = {}
    for name in ("127.OD1","127.OD2"):
        i = cluster.labels.index(name)
        direction = coords[i]-coords[cluster.labels.index("226.ZN")]
        radial[name] = float(-g[i] @ direction/np.linalg.norm(direction))
    return {"record_sha256":sha(path.read_bytes()),"max_abs_free_gradient_Eh_per_bohr":float(np.abs(g[cluster.movable]).max()),
            "net_force_norm_Eh_per_bohr":float(np.linalg.norm(g.sum(axis=0))),
            "force_on_O_projected_away_from_Zn_Eh_per_bohr":radial}


def check_water_response(path, cluster, coords, digest):
    r = json.loads(path.read_bytes())
    if (r["first_shell_input_sha256"] != digest or not r["water"] or r["state"] != cluster.state
            or r["start"] != cluster.start or set(r["groups"]) != {"reference", "control"}
            or r["second_shell_input_sha256"] != sha((DATA/"second-shell.json").read_bytes())):
        raise ValueError("mismatched water-with-environment calculation")
    out = {}
    for group, record in r["groups"].items():
        water = record["water_relaxation"]
        points = np.array(water["final_water_xyz_A"])
        radius = float(np.linalg.norm(points[0]-coords[cluster.labels.index("225.CU")]))
        lengths = np.linalg.norm(points[1:]-points[0],axis=1)
        if (points.shape != (3,3) or not np.isfinite(points).all()
                or not np.allclose(lengths, water["OH_lengths_A"],rtol=0,atol=1.e-9)
                or abs(radius-water["Cu_water_O_A"]) > 1.e-9
                or not 0 <= water["max_water_gradient_Eh_per_bohr"] <= 2.e-4
                or water["energy_change_Eh"] > 0):
            raise ValueError("inconsistent optimized water")
        out[group] = {"Cu_water_O_A": radius,"OH_lengths_A": lengths.tolist(),
                      "shortest_interfragment_contact_A":record["shortest_interfragment_contact_A"],
                      "closest_atoms":record["closest_atoms"]}
    return {"record_sha256":sha(path.read_bytes()),"groups":out}


def complementary_checks(directory, state, treatment, crystal_path):
    cluster, coords, digest = read_geometry(crystal_path)
    ligands = json.loads((directory/f"ligands-{state}-{treatment}.json").read_bytes())
    control = json.loads((directory/f"control-{state}-{treatment}.json").read_bytes())
    for record in (ligands, control):
        if (record["state"], record["water"], record["start"]) != (state, treatment == "wet", "crystal"):
            raise ValueError("case mismatch in ligand or control check")
    if ligands["input_sha256"] != digest or control["first_shell_input_sha256"] != digest:
        raise ValueError("ligand or control check belongs to a different geometry")
    if control["second_shell_input_sha256"] != sha((DATA/"second-shell.json").read_bytes()):
        raise ValueError("control check belongs to different second-shell fragments")
    contacts = ligands["contacts"]
    reciprocity = max(abs(v["minus_radial_mixed_derivative_Eh_per_bohr2"] - v["reciprocal_Eh_per_bohr2"])
                      for v in contacts.values())
    od2 = contacts["226.ZN/127.OD2"]["minus_radial_mixed_derivative_Eh_per_bohr2"]
    energy_error = abs(od2-ligands["Zn_OD2_minus_four_energy_mixed_derivative_Eh_per_bohr2"])
    reference = control["groups"]["reference"]["site_forces_Eh_per_bohr"]
    difference = {s: float(np.linalg.norm(np.array(force) - reference[s]))
                  for s,force in control["groups"]["control"]["site_forces_Eh_per_bohr"].items()}
    if (not np.isfinite([reciprocity, energy_error, *difference.values()]).all()
            or any(abs(v-control["control_minus_reference_force_norms_Eh_per_bohr"][s]) > 1.e-12 for s,v in difference.items())):
        raise ValueError("inconsistent force response")
    for pair, record in contacts.items():
        metal, atom = pair.split("/")
        u = coords[cluster.labels.index(atom)]-coords[cluster.labels.index(metal)]
        u /= np.linalg.norm(u)
        block = np.array(record["ligand_row_metal_column_block"])
        if (block.shape != (3,3) or not np.isfinite(block).all()
                or abs(float(u @ block @ u) + record["minus_radial_mixed_derivative_Eh_per_bohr2"]) > 1.e-10):
            raise ValueError("invalid or inconsistent ligand curvature")
    large = check_large(directory/f"large-{state}-{treatment}.json", cluster, coords, digest)
    hessian = None if cluster.water else check_full_hessian(
        directory, cluster, digest, np.array(json.loads(crystal_path.read_bytes())["metal_partial_hessian_Eh_per_bohr2"]))
    dft = None if cluster.water else check_dft(directory/f"zinc-dft-{state}.json", cluster, coords, digest)
    water = check_water_response(directory/f"control-water-{state}.json", cluster, coords, digest) if cluster.water else None
    full = check_full_dft(directory/"full-dft-reduced.json",cluster,coords,digest) if state=="reduced" and not cluster.water else None
    return {"full_reduced_DFT": full, "relaxed_water_with_second_shell": water, "dry_free_cartesian_hessian": hessian, "larger_caps": large, "dry_zinc_subsite_DFT": dft,
            "ligand_record_sha256": sha((directory/f"ligands-{state}-{treatment}.json").read_bytes()),
            "control_record_sha256": sha((directory/f"control-{state}-{treatment}.json").read_bytes()),
            "max_reciprocity_error_Eh_per_bohr2": reciprocity,
            "Zn_OD2_gradient_vs_energy_error_Eh_per_bohr2": energy_error,
            "Zn_Asp127_OD1_OD2_couplings_Eh_per_bohr2":
                [contacts[f"226.ZN/127.{a}"]["minus_radial_mixed_derivative_Eh_per_bohr2"] for a in ("OD1","OD2")],
            "control_minus_reference_force_norms_Eh_per_bohr": difference}


def compare(directory):
    literature = json.loads((DATA.parent / "qmmm-geometry.json").read_bytes())
    bridge = json.loads((DATA/"qmmm-bridge-water.json").read_bytes())
    if literature["literature_pdf_sha256"] != PDF_SHA or bridge["source_sha256"] != PDF_SHA:
        raise ValueError("unexpected QM/MM reference")
    cases, starts, responses = {}, {}, {}
    for state in STATES:
        for water in (False, True):
            key = state + ("-wet" if water else "-dry")
            results = []
            for start in STARTS:
                name = f"{key}-{start}"
                path = directory / f"{name}.json"
                cases[name] = inspect_case(path, state, water, start, literature, bridge)
                results.append(json.loads(path.read_bytes()))
            responses[key] = complementary_checks(directory, state, "wet" if water else "dry",
                                                 directory / f"{key}-crystal.json")
            first, second = results
            delta = np.array(second["final_xyz_A"]) - first["final_xyz_A"]
            distance_change = [abs(v-first["final_distances_A"][k]) for k,v in second["final_distances_A"].items()]
            starts[key] = {"balanced_minus_crystal_final_energy_Eh": second["final_energy_Eh"]-first["final_energy_Eh"],
                           "max_final_site_distance_difference_A": max(distance_change),
                           "all_atom_RMSD_in_fixed_frame_A": float(np.sqrt(np.mean((delta*delta).sum(axis=1))))}
    return {"scope": "Fixed-anchor gas-phase chain A small clusters. Energies compared only for identical compositions and states.",
            "crystal_sha256": SOURCE_PINS["2jlp.pdb"], "SOD3_QMMM_pdf_sha256": PDF_SHA,
            "finite_difference_metal_order": ["Cu.x","Cu.y","Cu.z","Zn.x","Zn.y","Zn.z"],
            "cases": cases, "starting_geometry_sensitivity": starts, "matched_force_checks": responses}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(compare(parser.parse_args().directory), indent=2, allow_nan=False))
