import json
import unittest

import numpy as np

from audit_amber_endpoints import digest
from audit_sequence_panel import PANEL
from fit_metal_springs import METALS
from metal_cluster import BOHR_A, DATA
from refit_metal_springs import FORCE_LIMIT, WET_CASES, checked_probe


ENV = DATA/"environment"


def read(name):
    return json.loads((ENV/(name+".json")).read_bytes())


class TestMetalFollowup(unittest.TestCase):
    def test_frozen_subunit_fit_and_withheld_cases(self):
        fit, score, replay = (read("tetramer-"+s) for s in ("fit","score","openmm"))
        sha = digest(ENV/"tetramer-fit.json")
        self.assertEqual((score["frozen_fit_sha256"],replay["fit_sha256"]),(sha,sha))
        self.assertEqual(set(score["exports"]),set(PANEL))
        records = list(fit["extra_training"].values()) + read("sampled-gfn2-forces")["training"]
        trained = {r["coords_sha256"] for r in records}
        self.assertEqual(len(trained),68)
        self.assertEqual(len(trained),fit["training_configurations"])
        holdout = score["new_R213G_perturbations"]
        self.assertEqual(set(holdout),{f"{c}-{i}" for c in "ABCD" for i in range(1,4)})
        cases = list(holdout.values())
        for construct,box in score["exports"].items():
            self.assertEqual(set(box),set("ABCD"))
            self.assertTrue(all(f"{construct}/{c}" in replay["errors_Eh_per_bohr"]["OD1+angles"] for c in box))
            cases.extend(box.values())
        self.assertEqual(len({r["coords_sha256"] for r in cases}),28)
        for r in cases:
            self.assertNotIn(r["coords_sha256"],trained)
            errors = np.linalg.norm(np.array(r["GFN2_force_Eh_per_bohr"])-r["predicted_Eh_per_bohr"],axis=1)
            np.testing.assert_allclose(errors,r["errors_Eh_per_bohr"],rtol=1.e-10,atol=1.e-12)
            self.assertEqual(r["pass"],bool(max(errors)<FORCE_LIMIT))
        self.assertTrue(all(r["pass"] for r in cases))
        self.assertTrue(score["GFN2_transfer_and_curvature_pass"])
        self.assertLess(replay["maximum_Eh_per_bohr"],1.e-8)
        for name in WET_CASES:
            _, _, (pbe,gfn) = checked_probe(ENV/(name+".json"),name)
            bounds = .5*np.linalg.norm(pbe-gfn,axis=1)
            np.testing.assert_allclose(bounds,score["joint_vacuum_bounds_Eh_per_bohr"][name])
            self.assertGreater(bounds[METALS.index("226.ZN")],FORCE_LIMIT)
        self.assertFalse(score["reduced_force_and_curvature_screen_pass"])

    def test_embedded_bounds_from_forces(self):
        for r in read("field-gradient-check").values():
            estimate = (r["minus_Eh"]-r["plus_Eh"])/(2*r["step_bohr"])
            actual = np.dot(r["direction"],r["force_Eh_per_bohr"])
            self.assertAlmostEqual(estimate,r["energy_projection_Eh_per_bohr"])
            self.assertAlmostEqual(abs(actual-estimate),r["error_Eh_per_bohr"])
            self.assertLess(r["error_Eh_per_bohr"],1.e-5)
        for name in WET_CASES:
            case = read("field-"+name.removeprefix("wet-"))
            self.assertEqual((case["case"],case["metal_order"],case["charge"],case["unpaired"]),
                             (name,list(METALS),2,0))
            self.assertEqual(case["vacuum_probe_sha256"],digest(ENV/(name+".json")))
            path = ENV/(name.removeprefix("wet-")+"-field.npz")
            self.assertEqual(case["field_sha256"],digest(path))
            with np.load(path,allow_pickle=False) as field:
                self.assertEqual(case["external_atoms"],len(field["charge_e"]))
            pbe = np.asarray(case["PBE_embedded_force_Eh_per_bohr"])
            gfn = np.asarray(case["GFN2_embedded_force_Eh_per_bohr"])
            differences = np.linalg.norm(pbe-gfn,axis=1)
            self.assertEqual(pbe.shape,(2,3))
            self.assertEqual(gfn.shape,(2,3))
            self.assertTrue(np.isfinite(differences).all())
            np.testing.assert_allclose(differences,case["method_separation_Eh_per_bohr"])
            np.testing.assert_allclose(differences/2,case["joint_error_lower_bound_Eh_per_bohr"])
            self.assertLess(max(case["GFN2_vacuum_replay_error_Eh_per_bohr"]),1.e-5)

    def test_embedded_model_predictions(self):
        results = read("field-model-scores")
        self.assertEqual(set(results["cases"]),set(WET_CASES))
        for label,summary in results["passes_both_hydrated_geometries"].items():
            for method in ("PBE","GFN2"):
                self.assertEqual(summary[method],all(case["models"][label]["pass"][method]
                                                     for case in results["cases"].values()))
            self.assertEqual(summary["joint"],summary["PBE"] and summary["GFN2"])
        charges = read("reduced-charges")
        q = charges["cases"][str(charges["weight"])]["charges_e"]
        old = read("pbe-transfer")["models"]
        for name,v in results["cases"].items():
            group = name.removeprefix("wet-")
            target = read("field-"+group)
            self.assertEqual(v["embedded_sha256"],digest(ENV/("field-"+group+".json")))
            labels,xyz,(_,bare) = checked_probe(ENV/(name+".json"),name)
            with np.load(ENV/(group+"-field.npz"),allow_pickle=False) as f:
                centers,values = f["xyz_A"]/BOHR_A,f["charge_e"]
            external = np.array(v["external_classical_force_Eh_per_bohr"])
            for i,metal in enumerate(METALS):
                pos = xyz[labels.index(metal)]/BOHR_A
                for axis,step in enumerate(np.eye(3)*1.e-4):
                    minus = q[metal]*sum(values/np.linalg.norm(pos-step-centers,axis=1))
                    plus = q[metal]*sum(values/np.linalg.norm(pos+step-centers,axis=1))
                    self.assertAlmostEqual((minus-plus)/2.e-4,external[i,axis],places=8)
            predictions = v["models"]
            for key,baseline,addition in (
                    ("corrected_GFN2","GFN2+response",target["GFN2_embedded_force_Eh_per_bohr"]-bare),
                    ("PBE_corrected_OD1","OD1+angles+response",external)):
                vacuum = np.array(old[baseline]["held_out"][name+"_PBE"]["predicted_Eh_per_bohr"]).reshape(2,3)
                np.testing.assert_allclose(predictions[key]["prediction_Eh_per_bohr"],vacuum+addition,atol=1.e-12)
            for pred in predictions.values():
                for method,errors in pred["errors_Eh_per_bohr"].items():
                    delta = np.array(pred["prediction_Eh_per_bohr"])-target[method+"_embedded_force_Eh_per_bohr"]
                    np.testing.assert_allclose(np.linalg.norm(delta,axis=1),errors)
                    self.assertEqual(max(errors)<FORCE_LIMIT,pred["pass"][method])

    def test_subsite_force_from_total_energies(self):
        archive = DATA/"results/zinc-dft-reduced.json"
        ref = json.loads(archive.read_bytes())
        i = ref["labels"].index("226.ZN")
        pbe, gfn = (np.array(ref[k+"_forces_Eh_per_bohr"])[i] for k in ("PBE","GFN2-xTB"))
        direction = (pbe-gfn)/np.linalg.norm(pbe-gfn)
        for name,method,basis in (("mp2-svp","MP2","def2-svp"),("mp2-tzvp","MP2","def2-tzvp"),
                                  ("pbe-tzvp","PBE","def2-tzvp")):
            r = read(name)
            self.assertEqual((r["method"],r["orbital_basis"],r["charge"],r["unpaired"]),(method,basis,1,0))
            self.assertEqual(r["reference_sha256"],digest(archive))
            np.testing.assert_allclose(r["direction"],direction)
            self.assertAlmostEqual(r["archived_projection_Eh_per_bohr"]["PBE"],pbe@direction)
            self.assertAlmostEqual(r["archived_projection_Eh_per_bohr"]["GFN2-xTB"],gfn@direction)
            energies = {row["step_bohr"]:row["total_Eh"] for row in r["energy_records"]}
            projected = [(energies[-h]-energies[h])/(2*h) for h in (.004,.002)]
            np.testing.assert_allclose(projected,[r["force_by_step_Eh_per_bohr"][h] for h in ("0.004","0.002")])
            self.assertLess(abs(projected[0]-projected[1]),5.e-5)
