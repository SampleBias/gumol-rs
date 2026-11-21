import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from audit_sequence_panel import sha
from audit_spring_feasibility import old_targets
from fit_metal_springs import DONORS, METALS, columns
from fit_sampled_site import angle_terms, checked_samples
from local_metal_response import energy_force, fit_response, local_coordinates
from metal_cluster import BOHR_A, DATA, read_geometry
from refit_metal_springs import CHOICES, FORCE_LIMIT, WET_CASES, checked_probe

RECORDS = DATA/"environment"


def read(name):
    return json.loads((RECORDS/name).read_bytes())


class TestMetalRepair(unittest.TestCase):
    def test_infeasibility_certificate_independent_of_solver_and_xml(self):
        reports = read("spring-feasibility.json")
        exported = read("exported-site-forces.json")
        cases = list(old_targets())
        _, labels0, dry, _ = cases[0]
        for choice, report in reports.items():
            fit = read(f"reduced-springs-{choice}.json")
            springs = fit["springs"]
            donors = [(s["metal"], s["donor"]) for s in springs]
            lengths = np.array([np.linalg.norm(dry[labels0.index(m)]-dry[labels0.index(d)])/BOHR_A for m,d in donors])
            coefficients = []
            for length, spr in zip(lengths, springs, strict=True):
                k = spr["k_Eh_per_bohr2"]
                shift = (spr["equilibrium_A"]-length*BOHR_A)/.5 if k else 0.
                coefficients.extend((k*(1-shift)/2, k*(1+shift)/2))
            rows = {}
            for name, labels, xyz, target in cases:
                if name in ("dry_PBE","wet_GFN2"):
                    value = fit["forces"][name+"_holdout"]
                else:
                    value = exported["cases"][name]["models"][choice]
                design = columns(xyz/BOHR_A, labels, donors, lengths)
                # Recover the fixed intercept from an archived physical prediction.
                intercept = np.ravel(value["predicted_Eh_per_bohr"])-design @ coefficients
                for i, (row, rhs) in enumerate(zip(design, target.ravel()-intercept, strict=True)):
                    rows[f"{name}/{METALS[i//3]}/{'xyz'[i%3]}"] = row, rhs
            cert = report["all_original_force_checks"]
            column_sums = np.zeros(len(coefficients))
            rhs_sum = 0.
            mass = 0.
            for part in cert["dual_certificate"]:
                self.assertIn(part["sign"], (-1,1))
                self.assertGreater(part["weight"], 0.)
                mass += part["weight"]
                row, rhs = rows[part["component"]]
                signed = part["weight"]*part["sign"]
                column_sums += signed*row
                rhs_sum += signed*rhs
            self.assertLessEqual(mass, 1.)
            self.assertGreater(mass, .99999)
            self.assertTrue(cert["strict_certificate_checked_with_rational_arithmetic"])
            self.assertGreater(column_sums.min(), -1.e-12)
            self.assertAlmostEqual(-rhs_sum, cert["component_lower_bound_Eh_per_bohr"], places=11)
            self.assertGreater(-rhs_sum, 2*FORCE_LIMIT)
            self.assertLess(max(report["finite_difference"]["max_component_errors_Eh_per_bohr"].values()), 1.e-8)

    def test_local_potential_reproduces_two_forces_and_its_energy_derivative(self):
        rng = np.random.default_rng(32)
        origin = rng.normal(size=6)
        shifted = origin + rng.normal(0., .03, size=6)
        first, second = rng.normal(0., .03, size=(2, 6))
        response = fit_response(origin, shifted, first, second)
        np.testing.assert_allclose(energy_force(response, origin)[1], first, atol=1.e-12)
        np.testing.assert_allclose(energy_force(response, shifted)[1], second, atol=1.e-12)
        trial = origin + rng.normal(0., .2, size=6)
        step = 1.e-5
        numeric = [(energy_force(response,trial-h)[0]-energy_force(response,trial+h)[0])/(2*step)
                   for h in step*np.eye(6)]
        np.testing.assert_allclose(energy_force(response,trial)[1], numeric, atol=1.e-9)
        np.testing.assert_allclose(energy_force(response, origin+100.)[1], 0.)
        with self.assertRaises(ValueError):
            fit_response(origin, origin, first, second)

    def test_frame_rotation_and_angular_forces(self):
        model, xyz, _ = read_geometry(DATA/"results/reduced-dry-crystal.json")
        labels = model.labels
        rig = np.array([[0.,1.,0.],[0.,0.,1.],[1.,0.,0.]])
        local, frame = local_coordinates(labels, xyz)
        moved, rotated = local_coordinates(labels, xyz @ rig.T + [5.,2.,-13.])
        np.testing.assert_allclose(moved, local, atol=1.e-12)
        np.testing.assert_allclose(rotated @ np.kron(np.eye(2),rig), frame, atol=1.e-12)
        _, _, analytic = angle_terms(labels, xyz, DONORS)
        for j in range(6):
            h = np.zeros_like(xyz)
            h[labels.index(METALS[j//3]), j%3] = 1.e-5*BOHR_A
            minus = angle_terms(labels, xyz-h, DONORS)[1]
            plus = angle_terms(labels, xyz+h, DONORS)[1]
            np.testing.assert_allclose(analytic[j], (plus-minus)/(2.e-5), atol=1.e-8)

    def test_sample_identity_and_train_test_separation(self):
        model, xyz, digest = read_geometry(DATA/"results/reduced-dry-crystal.json")
        from types import SimpleNamespace
        family = SimpleNamespace(model=model, dry=xyz, geometry_sha=digest)
        record = read("sampled-gfn2-forces.json")
        train = list(checked_samples(family, record, "training"))
        test = list(checked_samples(family, record, "holdout"))
        self.assertEqual((len(train),len(test)),(36,6))
        self.assertTrue(set(x.tobytes() for x,_ in train).isdisjoint(x.tobytes() for x,_ in test))
        record["holdout"][0]["coords_sha256"] = record["training"][0]["coords_sha256"]
        with self.assertRaisesRegex(ValueError, "geometry changed"):
            list(checked_samples(family, record, "holdout"))

    def test_angular_fit_export_readback_and_screen(self):
        fit = read("sampled-fits.json")
        transfer = read("sampled-transfer.json")
        engine = read("sampled-openmm.json")
        digest = sha((RECORDS/"sampled-fits.json").read_bytes())
        self.assertEqual((transfer["frozen_fit_sha256"],engine["fit_sha256"]), (digest,digest))
        self.assertTrue(transfer["hydrated_PBE_and_control_included"])
        for choice in CHOICES:
            name = choice+"+angles"
            terms = fit["models"][name]["terms"]
            self.assertEqual(len(terms["distances"]), 8 if choice=="both" else 7)
            self.assertEqual(len(terms["angles"]), 14 if choice=="both" else 13)
            for a in terms["angles"]:
                self.assertGreaterEqual(a["k_Eh_per_rad2"], 0.)
                if a["k_Eh_per_rad2"]:
                    self.assertTrue(0 <= a["equilibrium_rad"] <= np.pi)
            errors = transfer["models"][name]["errors_Eh_per_bohr"]
            local = [v for k,v in errors.items() if k.startswith(("SOD3", "perturbation")) or k=="wet_GFN2"]
            self.assertEqual(len(local), 11)
            self.assertLess(np.max(local), FORCE_LIMIT)
            self.assertGreater(max(errors["dry_PBE"]), FORCE_LIMIT)
            self.assertLess(max(max(v) for v in engine["errors_Eh_per_bohr"][name].values()), 1.e-8)
            subset = [v for k,v in errors.items() if "PBE" not in k]
            passed = np.max(subset) < FORCE_LIMIT and fit["models"][name]["full_GFN2_relative_curvature_error"] < .20
            self.assertEqual(transfer["models"][name]["all_GFN2_and_curvature_pass"], passed)

    def test_all_exported_subunit_results(self):
        transfer = read("tetramer-transfer.json")
        self.assertEqual(transfer["fit_sha256"], sha((RECORDS/"sampled-fits.json").read_bytes()))
        original = read("exported-site-forces.json")["cases"]
        self.assertEqual(set(transfer["cases"]), set(original))
        for name, case in transfer["cases"].items():
            self.assertEqual(set(case["chains"]), set("ABCD"))
            np.testing.assert_allclose(case["chains"]["A"]["GFN2_force_Eh_per_bohr"],
                                       original[name]["GFN2_force_Eh_per_bohr"], rtol=0, atol=1.e-7)
        for choice, passes in (("both",12),("OD1",15),("OD2",12)):
            sites = [max(v["metal_vector_errors_Eh_per_bohr"][choice]) < FORCE_LIMIT
                     for case in transfer["cases"].values() for v in case["chains"].values()]
            self.assertEqual(sum(sites), passes)

    def test_grid_response_replays_analytic_reference(self):
        comparison = read("grid-check.json")["steps_bohr"]
        coarse = comparison["0.0001"]["max_relative_L2"]
        fine = comparison["5e-05"]["max_relative_L2"]
        self.assertLess(coarse, 1.e-7)
        self.assertLess(fine, .3*coarse)
        labels, _, (pbe, _) = checked_probe(RECORDS/"dry-reference.json", "dry-reference")
        full = json.loads((DATA/"results/full-dft-reduced.json").read_bytes())
        analytic = -np.array(full["gradient_Eh_per_bohr"])[[labels.index(m) for m in METALS]]
        self.assertLess(np.linalg.norm(pbe-analytic, axis=1).max(), 1.e-5)

    def test_pbe_evidence_matches_geometry_and_all_scored_errors(self):
        fit = read("pbe-refits.json")
        score = read("pbe-transfer.json")
        self.assertEqual(score["frozen_fit_sha256"], sha((RECORDS/"pbe-refits.json").read_bytes()))
        probe_path = RECORDS/"dry-zinc-displacement.json"
        self.assertEqual(fit["displaced_probe_sha256"], sha(probe_path.read_bytes()))
        labels, shifted, (shifted_pbe, _) = checked_probe(probe_path, "dry-zinc-displacement")
        _, original, _ = read_geometry(DATA/"results/reduced-dry-crystal.json")
        indices = [labels.index(m) for m in METALS]
        full = json.loads((DATA/"results/full-dft-reduced.json").read_bytes())
        original_pbe = -np.array(full["gradient_Eh_per_bohr"])[indices]
        displacement = (shifted-original)[indices]/BOHR_A
        length = np.linalg.norm(displacement)
        self.assertAlmostEqual(length*BOHR_A, .04, places=11)
        np.testing.assert_allclose((original_pbe-shifted_pbe).ravel()/length, fit["PBE_secant_Eh_per_bohr2"])
        work = -.5*np.sum((original_pbe+shifted_pbe)*displacement)
        self.assertAlmostEqual(work, fit["PBE_directional_work_Eh"]["trapezoid"], places=12)
        self.assertAlmostEqual(read("dry-zinc-displacement.json")["SCF_energy_Eh"]-full["SCF_energy_Eh"],
                               fit["PBE_directional_work_Eh"]["actual_delta"], places=12)
        self.assertEqual(set(score["models"]), set(CHOICES) | {c+"+response" for c in (*CHOICES, "GFN2")}
                         | {c+"+angles+response" for c in CHOICES})
        self.assertEqual(fit["sampled_angular_fit_sha256"], sha((RECORDS/"sampled-fits.json").read_bytes()))
        for name in WET_CASES:
            labels, xyz, (pbe, gfn) = checked_probe(RECORDS/(name+".json"), name)
            self.assertEqual(len(labels), 105)
            bound = .5*np.linalg.norm(pbe-gfn, axis=1)
            np.testing.assert_allclose(bound, score["joint_method_lower_bounds_Eh_per_bohr"][name])
            for model in score["models"].values():
                record = model["held_out"][name+"_PBE"]
                expected = np.linalg.norm(pbe-record["predicted_Eh_per_bohr"], axis=1)
                np.testing.assert_allclose(expected, record["errors_Eh_per_bohr"])
                self.assertEqual(record["pass"], bool(max(expected)<FORCE_LIMIT))
                gfn_case = "wet_GFN2" if name=="wet-reference" else "wet-control_GFN2"
                other = model["held_out"][gfn_case]
                np.testing.assert_allclose(other["predicted_Eh_per_bohr"], record["predicted_Eh_per_bohr"],
                                           rtol=0, atol=1.e-7)
                self.assertTrue(np.all(np.maximum(expected,other["errors_Eh_per_bohr"])+1.e-7 >= bound))
        for key, model in fit["models"].items():
            if "response" in key:
                self.assertLess(max(model["displaced_PBE_training_errors_Eh_per_bohr"]), 1.e-10)
        with tempfile.TemporaryDirectory() as folder:
            bad = read("wet-control.json")
            bad["coords_A"][bad["labels"].index("226.ZN")][0] += .04
            path = Path(folder)/"wrong.json"
            path.write_text(json.dumps(bad))
            with self.assertRaisesRegex(ValueError,"different inputs"):
                checked_probe(path,"wet-control")
