"""Checks for the full-system GROMACS force comparator."""
import unittest

import numpy as np

from validate_popc_source_gromacs import compare


class ForceComparisonTests(unittest.TestCase):
    def test_detects_a_single_component_failure(self):
        expected = np.zeros((32512, 3))
        actual = expected.copy()
        actual[0, 0] = expected[0, 0] = 1e7
        actual[-1, -1] = .011
        self.assertEqual(compare(actual, expected, .01, 1e-4)['components_over_limit'], 1)

    def test_rejects_missing_and_nonfinite_values(self):
        actual = np.zeros((32512, 3))
        with self.assertRaises(ValueError):
            compare(actual[:-1], actual, .01, 1e-4)
        actual[1, 2] = np.nan
        with self.assertRaises(ValueError):
            compare(actual, np.zeros_like(actual), .01, 1e-4)


if __name__ == '__main__':
    unittest.main()
