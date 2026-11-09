"""Checks for the molecular thermostat timing reference."""
import unittest

import numpy as np
from openmm import unit

import validate_molecular_pressure_reference as molecular
import validate_molecular_refined_pressure as refined
import validate_molecular_thermostat_long as thermostat


class MolecularThermostatReference(unittest.TestCase):
    def test_temperature_and_bounded_thermostat_factor(self):
        velocities = np.zeros((5, 3))
        velocities[0, 0] = np.sqrt(6.*12.*thermostat.R/molecular.MASSES[0])
        self.assertAlmostEqual(thermostat.temperature(velocities), 6.)
        self.assertAlmostEqual(thermostat.thermostat_factor(velocities, 2.), 1.)
        velocities *= .001
        self.assertAlmostEqual(thermostat.thermostat_factor(velocities, 2.), 1.25)
        with self.assertRaises(ValueError):
            thermostat.thermostat_factor(np.zeros((5, 3)), 1.)

    def test_refined_pressure_matches_analytic_and_restores_state(self):
        box = molecular.BOXES[0].copy()
        q = molecular.TEMPLATE + np.array([1., 1., 1.])
        v = molecular.VELOCITIES.copy()
        system, integrator, barostat, ctx = refined.reference_context(q, v, box, 1.)
        calculated = refined.refined_pressure(ctx, q, v, box)
        expected = molecular.analytic_pressure(q, v, box)
        np.testing.assert_allclose(calculated, expected, rtol=0, atol=1e-6)
        state = ctx.getState(getPositions=True, getVelocities=True)
        np.testing.assert_allclose(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer), q, rtol=0, atol=0)
        np.testing.assert_allclose(state.getVelocities(asNumpy=True).value_in_unit(unit.nanometer/unit.picosecond), v, rtol=0, atol=0)


if __name__ == '__main__':
    unittest.main()
