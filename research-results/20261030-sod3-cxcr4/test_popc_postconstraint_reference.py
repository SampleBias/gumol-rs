"""Check that the POPC energy/force comparison rejects corrupted data."""
import unittest

import numpy as np

import validate_popc_postconstraint_reference as popc


class PopcPostconstraintComparison(unittest.TestCase):
    def test_comparison_detects_energy_and_force_mismatches(self):
        forces = np.zeros((8273, 3))
        self.assertTrue(popc.compare(10., forces, 10., forces)['passed'])
        self.assertFalse(popc.compare(11., forces, 10., forces)['passed'])
        altered = forces.copy()
        altered[123, 2] = .02
        result = popc.compare(10., altered, 10., forces)
        self.assertFalse(result['passed'])
        self.assertEqual(result['force_components_over_limit'], 1)
        self.assertEqual((result['max_force_error_atom'], result['max_force_error_axis']), (123, 2))

    def test_rejects_incomplete_or_nonfinite_arrays(self):
        valid = np.zeros((8273, 3))
        with self.assertRaises(ValueError):
            popc.compare(0., valid[:-1], 0., valid)
        valid[12, 1] = float('nan')
        with self.assertRaises(ValueError):
            popc.compare(0., valid, 0., valid)


if __name__ == '__main__':
    unittest.main()
