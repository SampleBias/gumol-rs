"""Checks for the NVE comparator and independent reference force."""
import unittest

import numpy as np
from openmm import unit

import validate_hydrogen_branch_gumol_nve as nve


class HydrogenBranchNVE(unittest.TestCase):
    def test_detects_nonfinite_and_out_of_limit_metrics(self):
        result = {'maximum': {key: 0. for key in nve.LIMITS}, 'first_failed_step': {}}
        nve.metric(result, 'position_nm', 2e-5, 7)
        self.assertEqual(result['first_failed_step']['position_nm'], 7)
        with self.assertRaises(ValueError):
            nve.metric(result, 'position_nm', float('nan'), 8)
        with self.assertRaises(ValueError):
            nve.valid_array([[0., float('nan'), 0.]], (1, 3))

    def test_reference_force_matches_analytic_lennard_jones(self):
        q = np.array([[1., 1., 1.], [1.109, 1., 1.], [1., 1.109, 1.],
                      [1., 1., 1.109], [1.36, 1., 1.]])
        system, integrator, context = nve.reference_context(np.array([3.1, 3.3, 8.]), .001, q, np.zeros((5, 3)))
        state = context.getState(getForces=True, getEnergy=True)
        force = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        ratio6 = (.3/.36)**6
        expected_energy = 4*.4*(ratio6**2-ratio6)
        expected_x = -24*.4*(2*ratio6**2-ratio6)/.36
        self.assertAlmostEqual(energy, expected_energy, places=12)
        self.assertAlmostEqual(force[0, 0], expected_x, places=11)
        np.testing.assert_allclose(force.sum(axis=0), np.zeros(3), rtol=0, atol=1e-12)


if __name__ == '__main__':
    unittest.main()
