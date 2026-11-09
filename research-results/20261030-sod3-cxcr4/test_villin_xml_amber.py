"""Failure controls for the independent protein force comparator."""
import unittest

import numpy as np

from validate_villin_xml_amber import force_check


class ForceComparisonTests(unittest.TestCase):
    def test_component_failure_is_not_hidden_by_large_other_force(self):
        expected = np.zeros((8867, 3))
        actual = expected.copy()
        expected[0, 0] = actual[0, 0] = 1e8
        actual[-1, -1] = .0101
        result = force_check(actual, expected, .01, 1e-4)
        self.assertEqual(result['components_over_limit'], 1)

    def test_shape_and_nonfinite_values_are_rejected(self):
        valid = np.zeros((8867, 3))
        with self.assertRaises(ValueError):
            force_check(valid[:-1], valid, .01, 1e-4)
        valid[0, 0] = np.nan
        with self.assertRaises(ValueError):
            force_check(valid, np.zeros_like(valid), .01, 1e-4)


if __name__ == '__main__':
    unittest.main()
