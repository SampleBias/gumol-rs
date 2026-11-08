import copy
import json
import unittest

from validate_phase02_heldout_scaled_pressure import GATE, compare


class HeldOutScaledPressureChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        report = json.loads((GATE / "scaled-force-heldout-reference.json").read_text())
        cls.case = report["result"]["cases"][0]

    def frames(self):
        return copy.deepcopy(self.case["off"]), copy.deepcopy(self.case["on"])

    def test_detects_perturbed_pressure_and_wrong_fixture(self):
        off, on = self.frames()
        self.assertEqual(compare(off, on, .001)["status"], "passed")
        on["pressure"][2][1] += .1
        self.assertEqual(compare(off, on, .001)["status"], "failed")
        off, on = self.frames()
        for data in (off, on):
            data["position"][0][1] += .01
        self.assertEqual(compare(off, on, .001)["status"], "failed")

    def test_rejects_nonfinite_or_shifted_timestamps(self):
        off, on = self.frames()
        on["force"][2][1] = float("nan")
        with self.assertRaises(ValueError):
            compare(off, on, .001)
        off, on = self.frames()
        on["box"][2][0] += .001
        with self.assertRaises(ValueError):
            compare(off, on, .001)

    def test_detects_unscaled_geometry(self):
        off, on = self.frames()
        on["position"][2][1] += .001
        self.assertEqual(compare(off, on, .001)["status"], "failed")


if __name__ == "__main__":
    unittest.main()
