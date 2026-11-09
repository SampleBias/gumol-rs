"""Tests for independent TIP3P periodic imaging and cutoff correction."""
import math
import unittest

import numpy as np

from validate_tip3p_trajectory import cutoff_adjustment, whole_waters
from trace_tip3p_first_failure import distances


class Tip3pReferenceTest(unittest.TestCase):
    def test_periodic_water_is_reconstructed_without_changing_geometry(self):
        box = np.array([1.55, 1.55, 1.55])
        q = np.tile(np.array([[1.50, .5, .5], [.04572, .5, .5], [1.47, .59, .5]]), (114, 1))
        whole = whole_waters(q, box)
        self.assertAlmostEqual(whole[1, 0]-whole[0, 0], .09572)
        self.assertAlmostEqual(np.linalg.norm(whole[2]-whole[0]), math.sqrt(.03**2+.09**2))

    def test_cutoff_correction_removes_new_pair_energy(self):
        box = np.array([3., 3., 3.])
        q = np.array([[0., 0., 0.], [.7001, 0., 0.]])
        plus, minus = q.copy(), q.copy()
        plus[1, 0], minus[1, 0] = .6999, .7002
        params = np.array([0., 0.])
        sigmas, epsilons = np.array([.3, .3]), np.array([1., 1.])
        value, count = cutoff_adjustment(q, plus, minus, box, box, box, np.array([0]), np.array([1]),
                                         params, sigmas, epsilons)
        s6 = (.3/.6999)**6
        self.assertEqual(count, 1)
        self.assertAlmostEqual(value, -4*(s6*s6-s6), places=12)

    def test_rejects_ambiguous_baseline_membership(self):
        box = np.array([3., 3., 3.])
        q = np.array([[0., 0., 0.], [.7, 0., 0.]])
        with self.assertRaisesRegex(ValueError, 'ambiguous baseline'):
            cutoff_adjustment(q, q, q, box, box, box, np.array([0]), np.array([1]),
                              np.array([1., -1.]), np.array([.3, .3]), np.array([1., 1.]))

    def test_trace_detects_periodic_cutoff_membership_change(self):
        box = np.array([3., 3., 3.])
        first = np.array([[.1, 0., 0.], [2.40001, 0., 0.]])
        second = np.array([[.1, 0., 0.], [2.39999, 0., 0.]])
        pair_i, pair_j = np.array([0]), np.array([1])
        self.assertTrue(distances(first, box, pair_i, pair_j)[0] < .7)
        self.assertFalse(distances(second, box, pair_i, pair_j)[0] < .7)


if __name__ == '__main__':
    unittest.main()
