import copy
import json
import unittest

import numpy as np

from validate_phase02_scaled_force_impulses import SOURCE, compare, reference


class ScaledForceImpulseChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        state = json.loads(SOURCE.read_text())["input"]
        cls.expected = reference(state, 0.001)

    def actual(self):
        frames = [{"step": i, **copy.deepcopy(frame)} for i, frame in enumerate(self.expected)]
        return {"schema_version": 1, "dt_fs": 1.0, "frames": frames}

    def test_reference_and_zero_force_negative_control(self):
        actual = self.actual()
        self.assertEqual(compare(actual, self.expected, 0.001)["status"], "passed")
        actual["frames"][1]["forces_kj_mol_nm"] = np.zeros((4, 3)).tolist()
        self.assertEqual(compare(actual, self.expected, 0.001)["status"], "failed")

    def test_impulse_and_timing_perturbations_fail(self):
        actual = self.actual()
        actual["frames"][2]["trace"]["position_virial_kj_mol"][0][0] += 0.01
        self.assertEqual(compare(actual, self.expected, 0.001)["status"], "failed")
        actual = self.actual()
        actual["frames"][2]["trace"]["applied_scale"][0][0] = 1.0
        self.assertEqual(compare(actual, self.expected, 0.001)["status"], "failed")

    def test_rejects_missing_and_nonfinite_data(self):
        actual = self.actual()
        actual["frames"][1]["trace"]["feedback_bar"][0][0] = float("nan")
        with self.assertRaises(ValueError):
            compare(actual, self.expected, 0.001)
        actual = self.actual()
        actual["frames"][1]["positions_nm"].pop()
        with self.assertRaises(ValueError):
            compare(actual, self.expected, 0.001)


if __name__ == "__main__":
    unittest.main()
