"""Controls for the diagonal affine cutoff-crossing predicate."""
import unittest

import numpy as np

from audit_popc_strain_cutoff import crossing, scalar_crossing


class StrainCrossing(unittest.TestCase):
    def test_crossings_and_non_crossings_match_scalar(self):
        delta = np.array([[9.9999, 0., 0.], [10.0001, 0., 0.],
                          [9., 0., 0.], [0., 9.9999, 0.]])
        expected = [True, True, False, False]
        result = crossing(delta, 0, 5e-5)
        self.assertEqual(result.tolist(), expected)
        self.assertEqual([scalar_crossing(row, 0, 5e-5) for row in delta], expected)
        self.assertEqual(crossing(delta, 1, 5e-5).tolist(), [False, False, False, True])


if __name__ == '__main__':
    unittest.main()
