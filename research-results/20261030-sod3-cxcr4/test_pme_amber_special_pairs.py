"""Failure controls for the Amber PME special-pair comparison."""
import unittest

import numpy as np

from validate_pme_amber_special_pairs import EXCLUDED, SCALED, energy_change, force_check


class SpecialPairChecks(unittest.TestCase):
    def test_comparison_detects_bad_force_and_energy_change(self):
        reference = np.zeros((6, 3))
        self.assertTrue(force_check(reference, reference)['passed'])
        wrong = reference.copy()
        wrong[2, 1] = .02
        self.assertEqual(force_check(wrong, reference)['components_over_limit'], 1)
        self.assertTrue(energy_change(2., 1., 5., 4.)['passed'])
        self.assertFalse(energy_change(2.1, 1., 5., 4.)['passed'])

    def test_explicit_special_pairs_are_disjoint(self):
        excluded, scaled = set(EXCLUDED), set(SCALED)
        self.assertEqual(len(excluded), 8)
        self.assertEqual(scaled, {(0, 3), (1, 4)})
        self.assertFalse(excluded & scaled)
        self.assertIn((0, 4), excluded)


if __name__ == '__main__':
    unittest.main()
