"""Check cutoff endpoint distances and baseline-aware energy corrections."""
import unittest

import numpy as np

import validate_ewald_lj_baseline_correction as correction
import validate_popc_baseline_cutoff_pressure as popc


class PopcBaselineCorrection(unittest.TestCase):
    def test_endpoint_distances_respect_scaled_periodic_cell(self):
        box = np.array([3., 3., 3.])
        delta = np.array([[4., 0., 0.], [.9, 0., 0.]])
        centers = np.array([[3.2, 0., 0.], [.2, 0., 0.]])
        plus, minus = popc.endpoint_distances(delta, centers, box, 0, 1e-5)
        self.assertGreater(plus[0], 1.)
        self.assertLess(minus[0], 1.)
        self.assertLess(plus[1], 1.)
        self.assertLess(minus[1], 1.)

    def test_outside_baseline_does_not_add_an_inside_force(self):
        # Minus endpoint contains -0.3 kJ/mol that is absent in the baseline.
        adjustment = correction.correct_difference(0., 0., False, False, True, -.2, -.3)
        self.assertAlmostEqual(adjustment, -.3)


if __name__ == '__main__':
    unittest.main()
