import copy
import json
import unittest

from validate_phase02_scaled_force_pressure import GATE, compare


class ScaledForcePressureChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        report = json.loads((GATE / "scaled-force-pressure-reference.json").read_text())
        cls.case = report["result"]["cases"][0]

    def test_reproduces_reference_and_rejects_perturbed_pressure(self):
        off, on = copy.deepcopy(self.case["off"]), copy.deepcopy(self.case["on"])
        self.assertEqual(compare(off, on, .001)["status"], "passed")
        on["pressure"][1][1] += .1
        self.assertEqual(compare(off, on, .001)["status"], "failed")

    def test_rejects_time_and_nonfinite_data(self):
        off, on = copy.deepcopy(self.case["off"]), copy.deepcopy(self.case["on"])
        on["force"][1][1] = float("nan")
        with self.assertRaises(ValueError):
            compare(off, on, .001)
        off, on = copy.deepcopy(self.case["off"]), copy.deepcopy(self.case["on"])
        on["box"][1][0] = .002
        with self.assertRaises(ValueError):
            compare(off, on, .001)

    def test_rejects_wrong_saved_phase(self):
        off, on = copy.deepcopy(self.case["off"]), copy.deepcopy(self.case["on"])
        on["position"][1][1:] = off["position"][1][1:]
        self.assertEqual(compare(off, on, .001)["status"], "failed")


if __name__ == "__main__":
    unittest.main()
