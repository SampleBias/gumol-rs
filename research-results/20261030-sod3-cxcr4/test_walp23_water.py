"""Adversarial checks for the WALP23 static force comparator."""
import unittest

import numpy as np

from validate_walp23_water import compare


class ForceComparisonTests(unittest.TestCase):
    def test_detects_one_bad_component_among_large_forces(self):
        expected = np.zeros((11, 3))
        actual = expected.copy()
        actual[0, 0] = expected[0, 0] = 1e8
        actual[-1, -1] = .011
        self.assertEqual(compare(actual, expected, 11, .01, 1e-4)['components_over_limit'], 1)

    def test_rejects_missing_and_nonfinite_data(self):
        actual = np.zeros((11, 3))
        with self.assertRaises(ValueError):
            compare(actual[:-1], actual, 11, .01, 1e-4)
        actual[3, 1] = np.nan
        with self.assertRaises(ValueError):
            compare(actual, np.zeros_like(actual), 11, .01, 1e-4)


if __name__ == '__main__':
    unittest.main()
