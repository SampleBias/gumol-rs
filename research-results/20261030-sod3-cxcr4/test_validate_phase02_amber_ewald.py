import copy
import math
import unittest

import validate_phase02_amber_ewald as validation


class EwaldComparisonTests(unittest.TestCase):
    def setUp(self):
        self.valid = {
            "schema_version": 1,
            "coulomb_energy_kj_mol": -1.0,
            "other_energy_kj_mol": 0.0,
            "forces_kj_mol_nm": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        }

    def test_rejects_invalid_results(self):
        validation.validate_gumol(self.valid)
        for field, value in [("coulomb_energy_kj_mol", math.nan), ("other_energy_kj_mol", 0.1),
                             ("forces_kj_mol_nm", [[0.0, 0.0, 0.0]])]:
            data = copy.deepcopy(self.valid)
            data[field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                validation.validate_gumol(data)
        data = copy.deepcopy(self.valid)
        data["forces_kj_mol_nm"][1][0] = math.inf
        with self.assertRaises(ValueError):
            validation.validate_gumol(data)

    def test_force_tolerance_and_sensitivity(self):
        reference = [[100.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
        actual = copy.deepcopy(reference)
        actual[0][0] += 0.019
        actual[1][1] = 0.011
        checks = validation.force_checks(actual, reference)
        self.assertEqual(len(checks), 6)
        self.assertTrue(checks[0]["passed"])
        self.assertFalse(checks[4]["passed"])

    def test_two_atom_inpcrd_has_velocities_and_box(self):
        text = validation.inpcrd([[0.5, 0.5, 0.5], [0.9, 0.7, 0.6]])
        data = [float(value) for line in text.splitlines()[2:] for value in line.split()]
        self.assertEqual(data[6:12], [0.0] * 6)
        self.assertEqual(data[12:], [40.0, 40.0, 40.0, 90.0, 90.0, 90.0])


if __name__ == "__main__":
    unittest.main()
