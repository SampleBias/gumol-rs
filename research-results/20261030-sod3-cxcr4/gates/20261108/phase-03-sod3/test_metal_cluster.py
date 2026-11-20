import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from inspect_cluster_results import hydrogen_changes
from metal_cluster import BOHR_A, DATA, STATES, Z, prepare, read_geometry
from probe_metal_ligands import measure
from relax_metal_cluster import metal_block


class MetalClusterTests(unittest.TestCase):
    def test_species_and_anchors(self):
        for state in STATES:
            dry = prepare(state)
            wet = prepare(state, True)
            self.assertEqual(sum(~dry.movable), 14)
            self.assertEqual(dry.labels, wet.labels[:-3])
            self.assertEqual(wet.labels[-3:], ("2128.O", "2128.H1", "2128.H2"))
            self.assertEqual("113.HE2" in dry.labels, state == "reduced")
            self.assertEqual(sum(Z[e] for e in dry.elements)-2, 407 if state == "oxidized" else 408)
            self.assertTrue(np.array_equal(wet.coords[:-3], dry.coords))
            self.assertEqual(len(dry.labels), len(set(dry.labels)))

    def test_crystal_alternative_and_ligand_proton(self):
        first, second = prepare("oxidized"), prepare("reduced")
        for i, key in enumerate(first.labels):
            other = second.coords[second.labels.index(key)]
            if key == "225.CU":
                self.assertFalse(np.array_equal(first.coords[i], other))
            else:
                np.testing.assert_array_equal(first.coords[i], other)
        self.assertEqual(second.labels.count("113.HE2"), 1)
        with self.assertRaises(ValueError):
            prepare("unspecified")

    def test_balanced_start_preserves_carboxylate(self):
        for state in STATES:
            a, b = prepare(state), prepare(state, start="balanced")
            select = [a.labels.index(s) for s in ("127.CB", "127.CG", "127.OD1", "127.OD2")]
            unaffected = [i for i in range(len(a.labels)) if i not in select[2:]]
            np.testing.assert_array_equal(a.coords[unaffected], b.coords[unaffected])
            def distances(c):
                p = c.coords[select]
                return np.linalg.norm(p[:,None]-p[None,:],axis=-1)
            np.testing.assert_allclose(distances(a), distances(b), atol=1.e-12)
            d = b.distances(b.coords)
            self.assertAlmostEqual(d["226.ZN/127.OD1"], d["226.ZN/127.OD2"], places=10)

    def test_geometry_rejects_reordered_atoms_and_shifted_anchors(self):
        c = prepare("reduced")
        from metal_cluster import PINS
        data = {"input_sha256": PINS, "state": c.state, "water": False, "start":"crystal",
                "elements": list(c.elements), "labels": list(c.labels), "formal_charge": 2,
                "unpaired": 0, "final_xyz_A": c.coords.tolist()}
        with tempfile.TemporaryDirectory() as td:
            path = Path(td)/"result.json"
            data["labels"].reverse()
            path.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "identities"):
                read_geometry(path)
            data["labels"].reverse()
            data["final_xyz_A"][c.labels.index("96.CH3")][0] += 0.01
            path.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "anchors"):
                read_geometry(path)

    def test_curvature_order_and_units_with_harmonic_pair(self):
        c = prepare("reduced")
        p = c.coords / BOHR_A
        m, i = (c.labels.index(s) for s in ("226.ZN", "127.OD2"))
        u = p[i]-p[m]
        u /= np.linalg.norm(u)
        stiffness = 0.37
        class Harmonic:
            @staticmethod
            def evaluate(x):
                projected = np.dot((x[i]-x[m])-(p[i]-p[m]), u)
                g = np.zeros_like(p)
                g[i] = stiffness*projected*u
                g[m] = -g[i]
                return 0.5*stiffness*projected**2, g
        h = metal_block(c, Harmonic(), p, 0.002)
        expected = np.zeros((6,6))
        expected[3:,3:] = stiffness*np.outer(u,u)
        np.testing.assert_allclose(h, expected, atol=1.e-10)
        r = measure(c, c.coords, p, Harmonic())
        pair = r["contacts"]["226.ZN/127.OD2"]
        self.assertAlmostEqual(pair["minus_radial_mixed_derivative_Eh_per_bohr2"], stiffness, places=9)
        self.assertAlmostEqual(pair["reciprocal_Eh_per_bohr2"], stiffness, places=9)
        self.assertAlmostEqual(r["Zn_OD2_minus_four_energy_mixed_derivative_Eh_per_bohr2"], stiffness, places=9)

    def test_transferred_proton_is_detected(self):
        c = prepare("reduced")
        self.assertEqual(hydrogen_changes(c,c.coords), [])
        final = c.coords.copy()
        final[c.labels.index("113.HE2")] = final[c.labels.index("127.OD2")] + [0.7,0,0]
        changed = hydrogen_changes(c,final)
        self.assertEqual([(r["H"],r["initial_parent"],r["final_nearest"]) for r in changed],
                         [("113.HE2","113.NE2","127.OD2")])

    def test_second_shell_fragment_identity(self):
        r = json.loads((DATA/"second-shell.json").read_text())
        self.assertEqual(len(r["panel"]), 4)
        for name, record in r["panel"].items():
            self.assertEqual(record["environment"], "control" if "N180A_R186A" in name else "reference")
        for name, parts in r["fragments"].items():
            self.assertEqual([f["residue"] for f in parts], ["ALA","ALA"] if name=="control" else ["ASN","ARG"])
            self.assertEqual(sum(f["formal_charge"] for f in parts), int(name == "reference"))
            self.assertEqual(sum(len(f["labels"]) for f in parts), 16 if name=="control" else 34)

    def test_first_shell_heavy_atoms_match_all_intact_models(self):
        from build_common_core import residues, xyz
        from build_intact_panel import PANEL
        from build_model_targets import ROLES
        from build_site_coordinates import deposited_sites
        c = prepare("reduced")
        for construct in ROLES:
            chain = residues((PANEL/f"{construct}.pdb").read_text())["A"]
            for i, (label, element) in enumerate(zip(c.labels, c.elements)):
                if element == "H":
                    continue
                residue, atom = label.split(".")
                if element in ("Cu", "Zn"):
                    entry = deposited_sites()["A"][0]["Cu-A" if element == "Cu" else "Zn"]
                else:
                    entry = chain[int(residue)]["CA" if atom == "CH3" else atom]
                np.testing.assert_array_equal(c.coords[i], xyz(entry))

    def test_large_model_mapping_retains_backbone_and_excludes_small_cap_hydrogens(self):
        from check_large_cluster import embed
        for state in STATES:
            for water in (True, False):
                c = prepare(state, water)
                large, elements, coords, mapping = embed(c, c.coords)
                self.assertEqual(len(large), 199 - c.unpaired + 3*water)
                self.assertEqual(sum(Z[e] for e in elements)-2, 858 - c.unpaired + 10*water)
                self.assertEqual(mapping["96.CH3"], "96.CA")
                self.assertNotIn("96.H1", mapping)
                self.assertIn("96.N", large)
                self.assertEqual("113.HE2" in large, state=="reduced")
                for origin, dest in mapping.items():
                    np.testing.assert_array_equal(coords[large.index(dest)], c.coords[c.labels.index(origin)])

    def test_zinc_subsite_truncation_keeps_donors_and_caps_only_cut_bonds(self):
        from check_zinc_dft import zinc_subsite
        for state in STATES:
            c = prepare(state)
            labels, elements, coords, charge = zinc_subsite(c, c.coords)
            self.assertEqual(charge, int(state=="reduced"))
            self.assertEqual(sum(Z[e] for e in elements)-charge, 168)
            self.assertEqual(len([s for s in labels if s.endswith(".Hcap")]),4)
            self.assertNotIn("225.CU",labels)
            for label in ("113.ND1","121.ND1","124.ND1","127.OD1","127.OD2","226.ZN"):
                np.testing.assert_array_equal(coords[labels.index(label)],c.coords[c.labels.index(label)])
            for residue, joint, length in [(113,"CG",1.08),(121,"CG",1.08),(124,"CG",1.08),(127,"CB",1.09)]:
                a, b = (coords[labels.index(f"{residue}.{atom}")] for atom in (joint,"Hcap"))
                self.assertAlmostEqual(np.linalg.norm(a-b),length,places=10)

    def test_free_hessian_excludes_fixed_coordinates(self):
        from free_cluster_hessian import MASS_U, characterize, free_block, signed_wavenumbers
        points = np.zeros((3,3))
        generator = np.random.default_rng(113)
        factor = generator.normal(size=(9,9))
        curvature = factor.T @ factor
        class Harmonic:
            def evaluate(self, p):
                grad = curvature @ p.ravel()
                return float(0.5*p.ravel() @ grad), grad.reshape(p.shape)
        h = free_block(Harmonic(), points, [True,False,True], .002)
        free = [0,1,2,6,7,8]
        np.testing.assert_allclose(h, curvature[np.ix_(free,free)], atol=1.e-10)
        self.assertGreater(min(characterize(h)["symmetric_eigenvalues_Eh_per_bohr2"]),0)
        signed = signed_wavenumbers(np.diag([-1.,0.,4.])*MASS_U["Zn"],["Zn"])
        np.testing.assert_allclose(signed,[-5140.48714,0.,10280.97429],atol=1.e-5)

    def test_stored_calculations_and_numerical_checks(self):
        from inspect_cluster_results import compare
        report = compare(DATA/"results")
        stored = json.loads((DATA/"summary.json").read_bytes())
        def check_record(actual, saved):
            if isinstance(actual, dict):
                self.assertEqual(actual.keys(), saved.keys())
                for key in actual:
                    check_record(actual[key], saved[key])
            elif isinstance(actual, list):
                self.assertEqual(len(actual), len(saved))
                for first, second in zip(actual, saved):
                    check_record(first, second)
            elif isinstance(actual, float):
                self.assertAlmostEqual(actual, saved, delta=1.e-8)
            else:
                self.assertEqual(actual, saved)
        check_record(report, stored)
        self.assertEqual(set(report["cases"]),set(stored["cases"]))
        self.assertEqual(len(report["cases"]),8)
        for name, observed in report["cases"].items():
            self.assertEqual(observed["record_sha256"],stored["cases"][name]["record_sha256"])
            self.assertEqual(observed["hydrogen_parent_changes_or_long_bonds"],[])
        for name, observed in report["matched_force_checks"].items():
            expected = stored["matched_force_checks"][name]
            self.assertEqual(observed["ligand_record_sha256"],expected["ligand_record_sha256"])
            self.assertEqual(observed["control_record_sha256"],expected["control_record_sha256"])
            self.assertLess(observed["max_reciprocity_error_Eh_per_bohr2"],1.e-5)
            self.assertLess(observed["Zn_OD2_gradient_vs_energy_error_Eh_per_bohr2"],1.e-5)
            for k in ("full_reduced_DFT","dry_free_cartesian_hessian","dry_zinc_subsite_DFT","larger_caps","relaxed_water_with_second_shell"):
                if observed[k] is None:
                    self.assertIsNone(expected[k])
                else:
                    self.assertEqual(observed[k]["record_sha256"],expected[k]["record_sha256"])
