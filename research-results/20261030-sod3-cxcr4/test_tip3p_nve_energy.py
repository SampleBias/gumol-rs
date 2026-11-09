"""Check the analysis-only cutoff shift against independent OpenMM energies."""
import unittest

import numpy as np
import openmm as mm
from openmm import unit

from tip3p_nve_energy import cutoff_shift


class CutoffShiftTest(unittest.TestCase):
    def test_shift_removes_openmm_lj_energy_jump(self):
        system = mm.System()
        for _ in range(2):
            system.addParticle(12.)
        system.setDefaultPeriodicBoxVectors(mm.Vec3(3., 0., 0.), mm.Vec3(0., 3., 0.), mm.Vec3(0., 0., 3.))
        nb = mm.NonbondedForce()
        nb.setNonbondedMethod(mm.NonbondedForce.CutoffPeriodic)
        nb.setCutoffDistance(.7*unit.nanometer)
        nb.setUseDispersionCorrection(False)
        nb.addParticle(0., .3, 1.)
        nb.addParticle(0., .3, 1.)
        system.addForce(nb)
        integrator = mm.VerletIntegrator(.001*unit.picoseconds)
        context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
        s6 = (.3/.7)**6
        cutoff_value = 4*(s6*s6-s6)
        raw, corrected = [], []
        for distance in (.699999, .700001):
            xyz = np.array([[0., 0., 0.], [distance, 0., 0.]])
            context.setPositions(xyz*unit.nanometer)
            energy = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            raw.append(energy)
            corrected.append(energy+cutoff_shift(xyz, np.array([3., 3., 3.]), np.array([0]), np.array([1]),
                                                 np.array([cutoff_value]), .7))
        self.assertGreater(abs(raw[0]-raw[1]), .01)
        self.assertLess(abs(corrected[0]-corrected[1]), 1e-5)

    def test_periodic_pair_and_supplied_exclusions(self):
        xyz = np.array([[.1, 0., 0.], [2.5, 0., 0.], [.2, 0., 0.]])
        value = cutoff_shift(xyz, np.array([3., 3., 3.]), np.array([0]), np.array([1]), np.array([-.02]), .7)
        self.assertAlmostEqual(value, .02)

    def test_rejects_invalid_pair_arrays_and_coordinates(self):
        xyz, box = np.zeros((2, 3)), np.array([3., 3., 3.])
        with self.assertRaisesRegex(ValueError, 'different lengths'):
            cutoff_shift(xyz, box, np.array([0]), np.array([], dtype=int), np.array([1.]), .7)
        xyz[0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, 'invalid coordinates'):
            cutoff_shift(xyz, box, np.array([0]), np.array([1]), np.array([1.]), .7)


if __name__ == '__main__':
    unittest.main()
