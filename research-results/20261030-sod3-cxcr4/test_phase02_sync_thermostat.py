import copy
import json
import unittest

import validate_phase02_sync_thermostat as uncapped
import validate_phase02_sync_thermostat_heldout as heldout


class ThermostatComparisonChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.heldout = json.loads((heldout.GATE / "sync-thermostat-heldout-reference.json").read_text())
        cls.failed = json.loads((heldout.GATE / "sync-thermostat-initial.json").read_text())
        cls.control = json.loads((heldout.GATE / "sync-thermostat-heldout-control.json").read_text())

    def test_heldout_passes_and_original_uncapped_result_stays_failed(self):
        case = self.heldout["result"]["cases"][0]
        self.assertEqual(heldout.compare(case["gumol"], case["gromacs"], .001)["status"], "passed")
        old = self.failed["result"]["cases"][0]
        self.assertEqual(uncapped.compare(old["gumol"], old["gromacs"], .001)["status"], "failed")

    def test_missing_thermostat_effect_and_altered_pressure_fail(self):
        case = self.heldout["result"]["cases"][0]
        control = self.control["result"]["cases"][0]
        self.assertEqual(heldout.compare(control["gumol"], case["gromacs"], .001)["status"], "failed")
        gumol = copy.deepcopy(case["gumol"])
        gumol["frames"][30]["pressure_bar"][0][0] += .1
        self.assertEqual(heldout.compare(gumol, case["gromacs"], .001)["status"], "failed")

    def test_unsampled_nonfinite_state_is_rejected(self):
        case = self.heldout["result"]["cases"][0]
        gumol = copy.deepcopy(case["gumol"])
        gumol["frames"][51]["velocities_nm_ps"][0][0] = float("nan")
        with self.assertRaises(ValueError):
            heldout.compare(gumol, case["gromacs"], .001)


if __name__ == "__main__":
    unittest.main()
