"""Sanity checks for the synthetic hydrogen-branch comparison."""
import unittest
from unittest import mock

import numpy as np

import validate_hydrogen_branch_long as branch


class HydrogenBranchFixture(unittest.TestCase):
    def test_tetrahedral_geometry_and_masses(self):
        self.assertEqual(branch.MASSES.tolist(), [1., 12., 1., 1.])
        directions = np.array([branch.TEMPLATE[i] - branch.TEMPLATE[1] for i in (0, 2, 3)])
        gram = directions @ directions.T / branch.LENGTH**2
        np.testing.assert_allclose(np.diag(gram), 1., rtol=0, atol=1e-14)
        np.testing.assert_allclose(gram[np.triu_indices(3, 1)], -1./3., rtol=0, atol=1e-14)

    def test_all_expected_comparisons_have_positive_limits(self):
        self.assertEqual(len(branch.LIMITS), 9)
        self.assertTrue(all(np.isfinite(value) and value > 0 for value in branch.LIMITS.values()))

    def test_exception_does_not_count_as_a_completed_case(self):
        with mock.patch.object(branch.prior, 'full_step', side_effect=ValueError('invalid state')):
            result = branch.run_case(0, 1., 0.)
        self.assertFalse(result['passed'])
        self.assertEqual(result['steps_completed'], 0)
        self.assertEqual(result['failure'], {'type': 'ValueError', 'message': 'invalid state'})


if __name__ == '__main__':
    unittest.main()
