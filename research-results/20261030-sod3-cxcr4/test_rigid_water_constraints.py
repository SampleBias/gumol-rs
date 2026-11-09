"""Focused checks for explicit Amber water H-H constraint reconstruction."""
import math
import unittest

import openmm as mm
from openmm import app, unit
import numpy as np

from rigid_water_constraints import ensure_rigid_water
from prepare_popc_smoke_patch import maximum_constraint_error


def fixture():
    topology = app.Topology()
    chain = topology.addChain()
    residue = topology.addResidue('HOH', chain)
    o = topology.addAtom('O', app.element.oxygen, residue)
    a = topology.addAtom('H1', app.element.hydrogen, residue)
    b = topology.addAtom('H2', app.element.hydrogen, residue)
    topology.addBond(o, a)
    topology.addBond(o, b)
    system = mm.System()
    for mass in (16, 1, 1):
        system.addParticle(mass)
    system.addConstraint(0, 1, .09572)
    system.addConstraint(0, 2, .09572)
    angle = mm.HarmonicAngleForce()
    angle.addAngle(1, 0, 2, math.radians(104.52), 100.)
    system.addForce(angle)
    return system, topology


class RigidWaterTest(unittest.TestCase):
    def test_constructs_correct_third_distance_and_is_idempotent(self):
        system, topology = fixture()
        info, pairs = ensure_rigid_water(system, topology)
        self.assertEqual(info, {'waters': 1, 'added_hh_constraints': 1, 'total_constraints': 3})
        a, b, target = pairs[0]
        self.assertEqual((a, b), (1, 2))
        self.assertAlmostEqual(target, 2*.09572*math.sin(math.radians(104.52)/2), places=12)
        self.assertEqual(ensure_rigid_water(system, topology)[0]['added_hh_constraints'], 0)

    def test_rejects_wrong_existing_hh_target(self):
        system, topology = fixture()
        system.addConstraint(1, 2, .1*unit.nanometer)
        with self.assertRaisesRegex(ValueError, 'target differs'):
            ensure_rigid_water(system, topology)

    def test_rejects_missing_or_ambiguous_water_angle(self):
        system, topology = fixture()
        system.removeForce(0)
        with self.assertRaisesRegex(ValueError, 'angle is missing or ambiguous'):
            ensure_rigid_water(system, topology)
        system, topology = fixture()
        system.getForce(0).addAngle(2, 0, 1, 1.8, 100.)
        with self.assertRaisesRegex(ValueError, 'angle is missing or ambiguous'):
            ensure_rigid_water(system, topology)

    def test_constraint_monitor_detects_water_angle_distortion(self):
        system, topology = fixture()
        ensure_rigid_water(system, topology)
        angle = math.radians(104.52)
        xyz = np.array([[1., 1., 1.], [1.9572, 1., 1.],
                        [1.+.9572*math.cos(angle), 1.+.9572*math.sin(angle), 1.]])
        box = np.array([30., 30., 30.])
        self.assertLess(maximum_constraint_error(system, xyz, box), 1e-12)
        xyz[2] = [1.+.9572*math.cos(angle+.01), 1.+.9572*math.sin(angle+.01), 1.]
        self.assertGreater(maximum_constraint_error(system, xyz, box), 1e-4)


if __name__ == '__main__':
    unittest.main()
