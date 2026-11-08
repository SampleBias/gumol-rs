import copy
import math
import unittest

import validate_phase02_amber_lj as validation


class AmberComparisonTests(unittest.TestCase):
    def setUp(self):
        self.valid = {
            "schema_version": 1,
            "pair_energy_kj_mol": 1.0,
            "other_energy_kj_mol": 0.0,
            "forces_kj_mol_nm": [[0.0, 0.0, 0.0] for _ in range(6)],
        }

    def test_validates_finite_shape_and_other_energy(self):
        validation.validate_gumol(self.valid)
        for field, value in [("pair_energy_kj_mol", math.nan), ("other_energy_kj_mol", 0.1),
                             ("forces_kj_mol_nm", [[0.0, 0.0, 0.0]])]:
            data = copy.deepcopy(self.valid)
            data[field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                validation.validate_gumol(data)
        data = copy.deepcopy(self.valid)
        data["forces_kj_mol_nm"][0][0] = math.inf
        with self.assertRaises(ValueError):
            validation.validate_gumol(data)

    def test_force_tolerance_uses_reference_and_detects_difference(self):
        reference = [[0.0, 0.0, 0.0] for _ in range(6)]
        actual = copy.deepcopy(reference)
        reference[0][0] = 100.0
        actual[0][0] = 100.019
        actual[1][1] = 0.011
        checks = validation.compare_force(actual, reference)
        self.assertEqual(len(checks), 18)
        self.assertTrue(checks[0]["passed"])
        self.assertFalse(checks[4]["passed"])
        self.assertAlmostEqual(checks[0]["limit"], 0.02)

    def test_explicit_exclusion_negative_control_changes_only_list(self):
        fixture = {"amber_a_kcal_angstrom12": 425152.8, "amber_b_kcal_angstrom6": 583.2}
        correct = validation.amber_topology(fixture, 2.0)
        incorrect = validation.amber_topology(fixture, 2.0, remove_exclusion=True)
        self.assertEqual(correct.replace("       2       3       4       5       3", "       2       3       4       0       3"), incorrect)
        self.assertIn("%FLAG SCNB_SCALE_FACTOR\n%FORMAT(5E16.8)\n  2.00000000E+00", correct)


if __name__ == "__main__":
    unittest.main()
