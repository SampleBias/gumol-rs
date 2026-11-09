"""Check cutoff side detection for the POPC pressure comparison."""
import unittest

import numpy as np

import audit_popc_molecular_strain as endpoints
import validate_popc_molecular_pressure as pressure


class MolecularPressureCutoffChecks(unittest.TestCase):
    def test_detects_double_crossing_hidden_by_endpoint_xor(self):
        box = np.array([3., 3., 3.])
        delta = np.array([[1.-1e-10, 0., 0.]])
        shift = np.array([[0., 1., 0.]])
        plus, minus = pressure.sided_crossings(delta, shift, box, 1, 1e-4)
        self.assertTrue(bool(plus[0]))
        self.assertTrue(bool(minus[0]))
        self.assertFalse(bool(endpoints.crossing_flags(delta, shift, box, 1, 1e-4)[0]))

    def test_detects_single_sided_cutoff_crossing(self):
        box = np.array([3., 3., 3.])
        delta = np.array([[1., 0., 0.]])
        shift = np.array([[.2, 0., 0.]])
        plus, minus = pressure.sided_crossings(delta, shift, box, 0, 1e-5)
        self.assertNotEqual(bool(plus[0]), bool(minus[0]))


if __name__ == '__main__':
    unittest.main()
