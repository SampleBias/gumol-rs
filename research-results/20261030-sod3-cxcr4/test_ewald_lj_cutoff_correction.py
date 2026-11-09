"""Unit checks for the synthetic cutoff-jump correction."""
import math
import unittest

import validate_ewald_lj_cutoff_correction as correction


class CutoffCorrection(unittest.TestCase):
    def test_pair_energy_matches_scalar_expression(self):
        r, qi, qj, si, sj, ei, ej = 1.01, .4, -.7, .28, .32, .5, .8
        sigma, epsilon = (si+sj)/2, math.sqrt(ei*ej)
        expected = 4*epsilon*((sigma/r)**12-(sigma/r)**6)
        expected += correction.COULOMB*qi*qj*math.erfc(correction.ALPHA*r)/r
        self.assertAlmostEqual(correction.pair_energy(r, qi, qj, si, sj, ei, ej), expected, places=14)

    def test_both_crossing_directions_and_zero_correction(self):
        forward = correction.correct_difference(10., 9., False, True, -.2, -.3)
        reverse = correction.correct_difference(9., 10., True, False, -.3, -.2)
        self.assertAlmostEqual(forward, .8)
        self.assertAlmostEqual(reverse, -.8)
        self.assertNotEqual(forward, 10.-9.)
        self.assertEqual(correction.correct_difference(10., 9., True, True, -.2, -.3), 1.)


if __name__ == '__main__':
    unittest.main()
