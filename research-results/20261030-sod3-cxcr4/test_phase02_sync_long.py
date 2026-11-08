import copy
import json
import unittest

import numpy as np

import validate_phase02_sync_long_dimer as dimer
import validate_phase02_sync_long_water as water


class LongComparisonChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = []
        for module, filename in ((water, "sync-long-water-reference.json"), (dimer, "sync-long-dimer-reference.json")):
            report = json.loads((module.GATE / filename).read_text())
            cls.cases.append((module, report["result"]["cases"][0]))

    def test_detects_missing_constraint_pressure(self):
        for module, case in self.cases:
            gumol, reference = copy.deepcopy(case["gumol"]), copy.deepcopy(case["gromacs"])
            self.assertEqual(module.compare(gumol, reference, .001)["status"], "passed")
            for frame in gumol["frames"]:
                contribution = 2 * np.asarray(frame["position_virial_kj_mol"]) / np.prod(frame["box_nm"]) * (1e25 / 6.02214076e23)
                frame["pressure_bar"] = (np.asarray(frame["pressure_bar"]) - contribution).tolist()
            self.assertEqual(module.compare(gumol, reference, .001)["status"], "failed")

    def test_validates_unsampled_frames_and_recorded_scales(self):
        for module, case in self.cases:
            gumol, reference = copy.deepcopy(case["gumol"]), copy.deepcopy(case["gromacs"])
            gumol["frames"][51]["pressure_bar"][0][0] = float("nan")
            with self.assertRaises(ValueError):
                module.compare(gumol, reference, .001)
            gumol, reference = copy.deepcopy(case["gumol"]), copy.deepcopy(case["gromacs"])
            gumol["frames"][51]["applied_scale"][0][0] += .001
            self.assertEqual(module.compare(gumol, reference, .001)["status"], "failed")

    def test_rejects_bad_time_and_shared_fixture_change(self):
        for module, case in self.cases:
            gumol, reference = copy.deepcopy(case["gumol"]), copy.deepcopy(case["gromacs"])
            reference["pressure"][2][0] += .001
            with self.assertRaises(ValueError):
                module.compare(gumol, reference, .001)
            gumol, reference = copy.deepcopy(case["gumol"]), copy.deepcopy(case["gromacs"])
            gumol["frames"][0]["positions_nm"][0][0] += .01
            reference["position"][0][1] += .01
            self.assertEqual(module.compare(gumol, reference, .001)["status"], "failed")


if __name__ == "__main__":
    unittest.main()
