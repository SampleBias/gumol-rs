"""Checks for the proposed molecular-pressure reference."""
import unittest

import numpy as np

import validate_molecular_pressure_reference as molecular


class MolecularPressureReference(unittest.TestCase):
    def test_scaling_preserves_internal_vectors_and_moves_centroid(self):
        q = molecular.TEMPLATE + np.array([2., 1., 1.])
        box = molecular.BOXES[0]
        moved, new_box = molecular.scaled(q, box, 0, .01)
        np.testing.assert_allclose(moved[1:4]-moved[0], q[1:4]-q[0], atol=1e-15)
        self.assertAlmostEqual(np.mean(moved[:4, 0]), np.mean(q[:4, 0])*1.01)
        self.assertAlmostEqual(new_box[0], box[0]*1.01)

    def test_analytic_force_matches_energy_derivative(self):
        q = molecular.TEMPLATE.copy()
        box = molecular.BOXES[0]
        _, force = molecular.lj(q, box)
        h = 1e-6
        for axis in range(3):
            plus, minus = q.copy(), q.copy()
            plus[0, axis] += h
            minus[0, axis] -= h
            derivative = (molecular.lj(plus, box)[0]-molecular.lj(minus, box)[0])/(2*h)
            self.assertAlmostEqual(force[axis], -derivative, places=8)

    def test_rejects_ambiguous_images_and_cutoff(self):
        with self.assertRaises(ValueError):
            molecular.minimum_image(np.array([1.5, 0., 0.]), np.array([3., 3., 3.]))
        q = molecular.TEMPLATE.copy()
        q[4] = q[0] + [.8, 0., 0.]
        with self.assertRaises(ValueError):
            molecular.lj(q, molecular.BOXES[0])


if __name__ == '__main__':
    unittest.main()
