"""Failure controls for exploratory membrane assembly audits."""
import unittest

import numpy as np

from assemble_walp23_popc import minimum_to_peptide, remap_terms, verify_coefficients, verify_terms


class Parm:
    def __init__(self):
        self.parm_data = {'ATOM_TYPE_INDEX': [1, 2], 'NONBONDED_PARM_INDEX': [1, 2, 2, 3],
                          'LENNARD_JONES_ACOEF': [10., 20., 30.],
                          'LENNARD_JONES_BCOEF': [1., 2., 3.]}

    def ptr(self, name):
        assert name == 'NTYPES'
        return 2


class AssemblyAuditTests(unittest.TestCase):
    def test_periodic_overlap_is_not_missed(self):
        xyz = np.array([[9.9, 0., 0.]])
        peptide = np.array([[.2, 0., 0.]])
        self.assertAlmostEqual(minimum_to_peptide(xyz, [0], peptide, np.array([10., 10., 10.])), .3)

    def test_bonded_multiplicity_and_parameter_changes_fail(self):
        original = {('bond', 0, 1): [(1., 2.), (1., 3.)]}
        mapped = remap_terms(original, {0: 3, 1: 4})
        self.assertEqual(verify_terms(mapped, {('bond', 3, 4): [(1., 2.), (1., 3.)]})[0], 2)
        with self.assertRaises(ValueError):
            verify_terms(mapped, {('bond', 3, 4): [(1., 2.)]})
        with self.assertRaises(ValueError):
            verify_terms(mapped, {('bond', 3, 4): [(1., 2.), (1., 3.1)]})

    def test_cross_type_lj_override_is_detected(self):
        source, target = Parm(), Parm()
        self.assertEqual(verify_coefficients(source, target, [0, 1], 0)[0], 4)
        target.parm_data['LENNARD_JONES_ACOEF'][1] += 1.
        with self.assertRaises(ValueError):
            verify_coefficients(source, target, [0, 1], 0)


if __name__ == '__main__':
    unittest.main()
