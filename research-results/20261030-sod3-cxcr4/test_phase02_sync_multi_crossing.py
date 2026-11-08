import copy
import json
import unittest

import numpy as np

import validate_phase02_sync_multi_crossing as check


class MultiCrossingChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        report = json.loads((check.GATE / "sync-multi-crossing-reference.json").read_text())
        cls.case = report["result"]["cases"][0]

    def data(self):
        return copy.deepcopy(self.case["gumol"]), copy.deepcopy(self.case["gromacs"])

    def test_periodic_image_equivalence_and_pressure_failure(self):
        gumol, reference = self.data()
        self.assertEqual(check.compare(gumol, reference, .001)["status"], "passed")
        frame = gumol["frames"][20]
        frame["positions_nm"][1][0] += reference["box"][20][1]
        self.assertEqual(check.compare(gumol, reference, .001)["status"], "passed")
        gumol["frames"][20]["pressure_bar"][0][0] += .1
        self.assertEqual(check.compare(gumol, reference, .001)["status"], "failed")

    def test_missing_crossing_is_reported(self):
        gumol, reference = self.data()
        initial_fraction = gumol["frames"][0]["positions_nm"][0][0] / gumol["frames"][0]["box_nm"][0]
        for step, frame in enumerate(gumol["frames"]):
            frame["positions_nm"][0][0] = initial_fraction * frame["box_nm"][0]
            reference["position"][step][1] = initial_fraction * reference["box"][step][1]
        result = check.compare(gumol, reference, .001)
        self.assertEqual(result["status"], "failed")
        self.assertIsNone(result["crossings"]["C1_x"]["gumol_first_observed_step"])
        self.assertIsNone(result["crossings"]["C1_x"]["gromacs_first_observed_sample"])

    def test_rejects_nonfinite_and_ambiguous_cadence(self):
        gumol, reference = self.data()
        gumol["frames"][7]["velocities_nm_ps"][0][0] = float("nan")
        with self.assertRaises(ValueError):
            check.compare(gumol, reference, .001)
        positions = np.zeros((2, 1, 3))
        positions[1, 0, 0] = 1.5
        with self.assertRaises(ValueError):
            check.first_crossing(positions, np.full((2, 3), 3.0), 0, 0, (0, 1))


if __name__ == "__main__":
    unittest.main()
