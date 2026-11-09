"""Exercise baseline-aware cutoff membership accounting."""
import unittest

import validate_ewald_lj_baseline_correction as correction


class BaselineCutoffCorrection(unittest.TestCase):
    def test_inside_and_outside_baselines_choose_different_branches(self):
        inside = correction.correct_difference(10., 9., True, False, True, -.2, -.3)
        outside = correction.correct_difference(10., 9., False, False, True, -.2, -.3)
        self.assertAlmostEqual(inside, .8)
        self.assertAlmostEqual(outside, .7)
        reverse = correction.correct_difference(9., 10., False, True, False, -.3, -.2)
        self.assertAlmostEqual(reverse, -outside)

    def test_double_crossing_uses_unstrained_membership(self):
        corrected = correction.correct_difference(10., 9., True, False, False, -.2, -.3)
        self.assertAlmostEqual(corrected, 1.1)
        unchanged = correction.correct_difference(10., 9., False, False, False, -.2, -.3)
        self.assertEqual(unchanged, 1.)


if __name__ == '__main__':
    unittest.main()
