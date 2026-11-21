import copy
import csv
import json
from pathlib import Path
import unittest

import numpy as np

from audit_sequence_panel import sha
from fit_metal_springs import nonbonded
from fit_site_charges import design, fit
from inspect_site_environment import inspect, report
from metal_cluster import DATA, read_geometry


class TestParameterChecks(unittest.TestCase):
    def test_charge_fit_preserves_constraints_and_predicts_an_unused_point(self):
        centers = np.array([[0.,0.,0.],[2.,0.,0.],[0.,3.,0.]])
        training = np.array([[x,y,z] for x in (-2,1,4,6) for y in (-3,2,5) for z in (1,3)])
        x = design(training,centers)
        q = np.array([.5,.5,1.])
        constraints = np.array([[1.,1.,1.],[1.,-1.,0.]])
        actual, _ = fit(x,x@q,np.array([.4,.4,1.2]),constraints,np.array([2.,0.]),1.e-7)
        np.testing.assert_allclose(constraints@actual,[2.,0.],atol=1.e-11)
        holdout = design(np.array([[3.,4.,5.]]),centers)
        np.testing.assert_allclose(holdout@actual,holdout@q,atol=1.e-6)
        with self.assertRaisesRegex(ValueError,"grid geometry"):
            design(centers,centers)

    def test_classical_metal_forces_match_energy_derivatives(self):
        points = np.array([[0.,0.,0.],[5.,1.,0.],[-3.,4.,1.]])
        q,sigma,eps = np.array([.8,1.5,-.6]),np.array([2.5,3.,4.2]),np.array([.001,.002,.003])
        def energy(pos):
            e=0.
            for i,j in ((0,1),(0,2),(1,2)):
                r=np.linalg.norm(pos[i]-pos[j])
                a=((sigma[i]+sigma[j])/(2*r))**6
                e += q[i]*q[j]/r+4*np.sqrt(eps[i]*eps[j])*(a*a-a)
            return e
        result = nonbonded(points,[0,1],(q,sigma,eps)).reshape(2,3)
        for i in range(2):
            for k in range(3):
                shift=np.zeros_like(points)
                shift[i,k] = 1.e-5
                self.assertAlmostEqual(result[i,k],(energy(points-shift)-energy(points+shift))/2.e-5,places=8)

    def test_relaxation_rejects_shifted_anchor_and_false_distance(self):
        record = json.loads((DATA/"environment/reduced-reference-dry.json").read_bytes())
        self.assertTrue(inspect(record)["reference_screen_pass"])
        for key in ("anchor","distance"):
            altered = copy.deepcopy(record)
            if key=="anchor":
                altered["final_xyz_A"][altered["labels"].index("113.CB")][0] += .05
            else:
                altered["site_distances_A"]["225.CU/226.ZN"] += .05
            with self.assertRaises(ValueError):
                inspect(altered)

    def test_second_shell_summary_replays_all_eight_geometries(self):
        cases = report()
        stored = json.loads((DATA/"environment/summary.json").read_bytes())
        self.assertEqual(len(cases), 8)
        self.assertEqual(cases.keys(), stored.keys())
        for name, case in cases.items():
            self.assertEqual(case["record_sha256"], stored[name]["record_sha256"])
            self.assertEqual(case["reference_screen_pass"], stored[name]["reference_screen_pass"])
            np.testing.assert_allclose(case["Cu_Zn_Cu_His_sorted_Zn_Asp_A"],
                                       stored[name]["Cu_Zn_Cu_His_sorted_Zn_Asp_A"])

    def test_whole_panel_evidence(self):
        directory = Path(__file__).resolve().parent/"solvated-panel"
        inventory = json.loads((directory/"comparison.json").read_bytes())
        solvent = json.loads((directory/"solvent-relaxation.json").read_bytes())
        self.assertEqual(set(inventory),{"SOD3_reference","SOD3_C195S_mature","SOD3_R213G_mature","SOD3_N180A_R186A_mature"})
        with (directory/"atom-selections.tsv").open() as stream:
            selected = [r for r in csv.DictReader(stream, delimiter="\t") if r["selection"] == "metal_ion"]
        self.assertEqual(len(selected), 8)
        crystal = json.loads((directory.parent/"qmmm-geometry.json").read_bytes())["crystal"]
        for construct,entry in inventory.items():
            recon, single = entry["readback"],entry["single_point"]
            self.assertEqual(construct,recon["construct"])
            self.assertTrue(recon["forcefield_export_screen_pass"])
            self.assertEqual(recon["particles"],single["gumol"]["atoms"])
            self.assertEqual(entry["gumol_validate"]["atoms"],recon["particles"])
            self.assertEqual(single["topology_sha256"],recon["files_sha256"]["system.prmtop"])
            self.assertEqual(single["coordinates_sha256"],recon["files_sha256"]["system.inpcrd"])
            self.assertEqual(len(recon["disulfides"]),10)
            self.assertEqual(recon["glycosylated_Asn89"],4)
            self.assertTrue(np.isfinite(single["metal_force_vector_errors_kJ_mol_nm"]).all())
            self.assertEqual(len(single["metal_force_vector_errors_kJ_mol_nm"]),8)
            sites = entry["metal_sites"]
            for row in selected:
                site = sites[row["chain"]]
                metal = row["mature_or_hetero"] + "." + row["atom"]
                self.assertEqual(site["amber_indices"][metal], int(row[construct]))
            site_errors = [error for site in sites.values() for error in site["force_vector_errors_kJ_mol_nm"].values()]
            self.assertEqual(sorted(site_errors), sorted(single["metal_force_vector_errors_kJ_mol_nm"]))
            for chain, site in sites.items():
                reference = crystal[f"{chain}/Cu-A"]
                distances = site["distances_A"]
                self.assertAlmostEqual(distances["225.CU/226.ZN"], reference["Cu_Zn_A"], delta=.00051)
                for element, metal in (("Cu","225.CU"), ("Zn","226.ZN")):
                    for atom in reference[element]:
                        label = atom["atom"][3:]  # HIS96.ND1 -> 96.ND1
                        if f"{metal}/{label}" in distances:
                            self.assertAlmostEqual(distances[f"{metal}/{label}"], atom["distance_A"], delta=.00051)
            self.assertEqual(single["screen_pass"],abs(single["delta_energy_kJ_mol_atom"])<.01 and
                             single["rms_force_component_error_kJ_mol_nm"]<2. and max(single["metal_force_vector_errors_kJ_mol_nm"])<2.)
            relaxed = solvent[construct]
            self.assertEqual(relaxed["input_sha256"], recon["files_sha256"])
            self.assertNotEqual(relaxed["restart_sha256"], single["coordinates_sha256"])
            self.assertEqual(relaxed["gumol_validate"]["atoms"], recon["particles"])
            self.assertEqual(relaxed["gumol_validate"]["status"], "ok")
            self.assertLessEqual(relaxed["max_fixed_solute_displacement_A"], 1.e-6)
            for metric in ("potential_kJ_mol","solvent_max_force_kJ_mol_nm","solvent_force_RMS_component_kJ_mol_nm"):
                self.assertLess(relaxed["final"][metric], relaxed["initial"][metric])

    def test_embedding_uses_the_same_geometry_and_identified_box(self):
        env = DATA/"environment"
        boxes = json.loads((DATA.parent/"solvated-panel/comparison.json").read_bytes())
        vacuum = json.loads((DATA/"results/zinc-dft-reduced.json").read_bytes())
        xyz = np.array(vacuum["xyz_A"])
        labels = vacuum["labels"]
        for label in ("reference", "control"):
            result = json.loads((env/f"embedded-{label}.json").read_bytes())
            box = boxes[result["construct"]]["readback"]["files_sha256"]
            self.assertEqual(result["topology_sha256"], box["system.prmtop"])
            self.assertEqual(result["coordinates_sha256"], box["system.inpcrd"])
            self.assertEqual(result["field_sha256"], sha((env/f"{label}-field.npz").read_bytes()))
            self.assertEqual(result["geometry_sha256"], vacuum["parent_sha256"])
            self.assertEqual(result["labels"], labels)
            for atom in ("127.OD1", "127.OD2"):
                i = labels.index(atom)
                axis = xyz[i] - xyz[labels.index("226.ZN")]
                radial = result["oxygen_radial_forces_Eh_per_bohr"][atom]
                projected = np.dot(result["forces_Eh_per_bohr"][i], axis/np.linalg.norm(axis))
                self.assertAlmostEqual(radial["embedded"], projected)
                self.assertAlmostEqual(radial["vacuum"], vacuum["force_on_O_projected_away_from_Zn_Eh_per_bohr"][atom]["PBE"])

    def test_stored_charge_and_spring_screens(self):
        env = DATA/"environment"
        charge_bytes = (env/"reduced-charges.json").read_bytes()
        record = json.loads(charge_bytes)
        model, coords, digest = read_geometry(DATA/"results/reduced-dry-crystal.json")
        self.assertEqual(record["geometry_sha256"], digest)
        archive = env/"reduced-esp.npz"
        self.assertEqual(record["esp_sha256"], sha(archive.read_bytes()))
        with np.load(archive, allow_pickle=False) as grid:
            matrix = design(grid["holdout_A"], coords)
            actual = grid["holdout_Eh_per_e"]
            for case in record["cases"].values():
                q = [case["charges_e"][name] for name in model.labels]
                self.assertAlmostEqual(sum(q), 2.)
                self.assertAlmostEqual(np.linalg.norm(matrix@q-actual)/np.linalg.norm(actual),
                                       case["rotated_grid_rrms"])
        central = record["cases"][str(record["weight"])]
        self.assertEqual(record["interpolation_screen_pass"], central["rotated_grid_rrms"] < .10)
        for choice in ("both", "OD1", "OD2"):
            springs = json.loads((env/f"reduced-springs-{choice}.json").read_bytes())
            self.assertEqual(springs["charge_fit_sha256"], sha(charge_bytes))
            self.assertEqual(springs["dry_sha256"], digest)
            oxygens = {s["donor"] for s in springs["springs"] if s["donor"].startswith("127.")}
            self.assertEqual(oxygens, {"127.OD1","127.OD2"} if choice=="both" else {"127."+choice})
            passed = springs["relative_dry_metal_hessian_error"] < .20
            for name, force in springs["forces"].items():
                errors = np.linalg.norm(np.subtract(force["target_Eh_per_bohr"], force["predicted_Eh_per_bohr"]), axis=1)
                np.testing.assert_allclose(force["metal_vector_errors_Eh_per_bohr"], errors)
                if "holdout" in name:
                    passed = passed and max(errors) < .005
            self.assertEqual(springs["transfer_screen_pass"], passed)

    def test_exported_geometry_holdouts_match_the_tested_packages(self):
        env = DATA/"environment"
        result = json.loads((env/"exported-site-forces.json").read_bytes())
        boxes = json.loads((DATA.parent/"solvated-panel/comparison.json").read_bytes())
        self.assertEqual(set(result["cases"]), set(boxes))
        self.assertEqual(result["metal_order"], ["225.CU","226.ZN"])
        labels = result["labels"]
        for choice, digest in result["spring_file_sha256"].items():
            self.assertEqual(digest, sha((env/f"reduced-springs-{choice}.json").read_bytes()))
        for name, case in result["cases"].items():
            self.assertEqual(case["files_sha256"], boxes[name]["package"]["files_sha256"])
            xyz = np.array(case["coords_A"])
            for pair, expected in boxes[name]["metal_sites"]["A"]["distances_A"].items():
                i, j = (labels.index(a) for a in pair.split("/"))
                self.assertAlmostEqual(np.linalg.norm(xyz[i]-xyz[j]), expected)
            for fit in case["models"].values():
                errors = np.linalg.norm(np.subtract(fit["predicted_Eh_per_bohr"],case["GFN2_force_Eh_per_bohr"]), axis=1)
                np.testing.assert_allclose(fit["metal_vector_errors_Eh_per_bohr"], errors)
                self.assertEqual(fit["screen_pass"], max(errors) < .005)


class TestRawAmberEndpoints(unittest.TestCase):
    def test_raw_chain_assignment_and_selection_integrity(self):
        from audit_amber_endpoints import confirm_selection
        panel = DATA.parent/"solvated-panel"
        report = json.loads((panel/"endpoint-readback.json").read_bytes())
        tsv = panel/"atom-selections.tsv"
        self.assertEqual(report["selection_file_sha256"], sha(tsv.read_bytes()))
        for case in report["cases"].values():
            self.assertEqual(case["raw_amber_protein_chain_order"], list("ADBC"))
            self.assertEqual((case["common_backbone_atoms"], case["verified_metal_indices"]), (2624, 8))
        with tsv.open() as stream:
            row = next(csv.DictReader(stream, delimiter="\t"))
        identity = row["chain"], int(row["mature_or_hetero"]), row["atom"]
        wrong = {identity:int(row["SOD3_reference"])+1}
        with self.assertRaisesRegex(ValueError, "endpoint identity mismatch"):
            confirm_selection([row], "SOD3_reference", wrong)
