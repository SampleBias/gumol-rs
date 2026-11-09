"""Checks for the independent coupled-projection follow-up."""
import unittest

import numpy as np

import diagnose_coupled_projection as followup
import validate_coupled_constraint_pressure as coupled


class CoupledProjectionFollowup(unittest.TestCase):
    def setUp(self):
        self.masses = np.asarray(followup.MASSES[0])
        self.bonds = [(i, j, float(np.float32(np.linalg.norm(
            coupled.TEMPLATE[i] - coupled.TEMPLATE[j]))))
            for i, j in coupled.TOPOLOGIES['branch']]

    def test_decimal_position_and_velocity_satisfy_constraints(self):
        trial = coupled.TEMPLATE.copy()
        trial[0] += [.003, -.002, .001]
        _, values = followup.decimal_position(trial, self.masses, self.bonds, 60)
        position = np.array([float(x) for x in values]).reshape(4, 3)
        self.assertLess(followup.geometry(position, self.bonds), 1e-14)
        np.testing.assert_allclose(self.masses @ position, self.masses @ trial,
                                   rtol=0, atol=1e-13)
        velocity = np.array([float(x) for x in followup.decimal_velocity(
            position, coupled.RAW_V, self.masses, self.bonds, 60)]).reshape(4, 3)
        self.assertLess(followup.radial(position, velocity, self.bonds), 1e-14)
        np.testing.assert_allclose(self.masses @ velocity, self.masses @ coupled.RAW_V,
                                   rtol=0, atol=1e-13)

    def test_nonfinite_reference_cannot_pass(self):
        class NonfiniteProjector:
            def positions(self, trial):
                return np.full_like(trial, np.nan)

        result = followup.openmm_result('position', NonfiniteProjector(), None,
                                        coupled.TEMPLATE, coupled.TEMPLATE,
                                        self.masses, self.bonds)
        self.assertFalse(result['finite'])
        self.assertFalse(result['bounded'])
        self.assertFalse(result['passed'])


if __name__ == '__main__':
    unittest.main()
