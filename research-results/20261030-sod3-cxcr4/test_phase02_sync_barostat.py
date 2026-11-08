import copy
import json
import unittest

import numpy as np

from validate_phase02_sync_barostat import GATE, compare


class SynchronizedBarostatChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        report = json.loads((GATE / "sync-barostat-reference.json").read_text())
        cls.case = report["result"]["cases"][0]

    def data(self):
        return copy.deepcopy(self.case["gumol"]), copy.deepcopy(self.case["gromacs"])

    def test_recorded_comparison_and_omitted_constraint_virial(self):
        gumol, reference = self.data()
        self.assertEqual(compare(gumol, reference, .001)["status"], "passed")
        for frame in gumol["frames"]:
            volume = float(np.prod(frame["box_nm"]))
            candidate = np.asarray(frame["pressure_bar"])
            contribution = 2 * np.asarray(frame["position_virial_kj_mol"]) / volume * (1e25 / 6.02214076e23)
            frame["pressure_bar"] = (candidate - contribution).tolist()
        self.assertEqual(compare(gumol, reference, .001)["status"], "failed")

    def test_detects_pressure_scale_and_shared_fixture_changes(self):
        gumol, reference = self.data()
        gumol["frames"][2]["pressure_bar"][0][0] += .1
        self.assertEqual(compare(gumol, reference, .001)["status"], "failed")
        gumol, reference = self.data()
        gumol["frames"][1]["applied_scale"][0][0] += .001
        self.assertEqual(compare(gumol, reference, .001)["status"], "failed")
        gumol, reference = self.data()
        gumol["frames"][0]["positions_nm"][0][0] += .01
        reference["position"][0][1] += .01
        self.assertEqual(compare(gumol, reference, .001)["status"], "failed")

    def test_rejects_nonfinite_missing_and_shifted_data(self):
        gumol, reference = self.data()
        gumol["frames"][1]["pressure_bar"][0][0] = float("nan")
        with self.assertRaises(ValueError):
            compare(gumol, reference, .001)
        gumol, reference = self.data()
        reference["force"][2].pop()
        with self.assertRaises(ValueError):
            compare(gumol, reference, .001)
        gumol, reference = self.data()
        gumol["frames"][2]["time_ps"] += .001
        with self.assertRaises(ValueError):
            compare(gumol, reference, .001)


if __name__ == "__main__":
    unittest.main()
