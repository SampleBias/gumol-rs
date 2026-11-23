import unittest

import numpy as np
import openmm as mm
from openmm import unit
from scipy.spatial.transform import Rotation

from condition_membrane import damped_integrator, tangent_forces
from hydration_relaxation import relax_waters, rigid_water_forces


class ConditioningFollowupTests(unittest.TestCase):
    def test_rigid_water_translation_and_rotation_preserve_spectator_and_geometry(self):
        shape = np.array([[0., 0., 0.], [.09572, 0., 0.], [-.024, .0927, 0.]])
        start = np.vstack((shape+.4, shape+1.))
        target = start.copy()
        target[:3] = Rotation.from_rotvec([.07, -.09, .11]).apply(shape)+[.41, .395, .404]
        system = mm.System()
        external = mm.CustomExternalForce("6000*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        for name in ("x0", "y0", "z0"):
            external.addPerParticleParameter(name)
        for i, xyz in enumerate(target):
            system.addParticle(16. if i % 3 == 0 else 1.)
            external.addParticle(i, xyz)
        pairs = np.array([[0, 1], [0, 2], [1, 2], [3, 4], [3, 5], [4, 5]])
        lengths = np.linalg.norm(start[pairs[:,0]]-start[pairs[:,1]], axis=1)
        for (a,b), length in zip(pairs, lengths):
            system.addConstraint(int(a), int(b), length)
        physical_forces = np.arange(18, dtype=float).reshape(6,3)**2
        np.testing.assert_allclose(rigid_water_forces(start.reshape(2,3,3), physical_forces.reshape(2,3,3),
                                                     np.full(3,2.)).reshape(-1,3),
                                   tangent_forces(start, physical_forces, np.full(3,2.), pairs), atol=1e-12)
        system.addForce(external)
        context = mm.Context(system, damped_integrator(), mm.Platform.getPlatformByName("Reference"))
        context.setPositions(start)
        record = relax_waters(context, start, np.full(3, 2.), np.arange(6).reshape(2,3),
                              {"maximum_per_residue_tangent_force_rms_kj_mol_nm": 25., "maximum_tangent_force_atom_norm_kj_mol_nm": 100.})
        self.assertEqual(record["mobile_amber_indices"], [[1, 2, 3]])
        state = context.getState(positions=True)
        final = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        np.testing.assert_array_equal(final[3:], start[3:])
        np.testing.assert_allclose(np.linalg.norm(final[pairs[:,0]]-final[pairs[:,1]], axis=1),
                                   lengths, atol=2e-15, rtol=0)
        self.assertLess(np.linalg.norm(final[:3]-target[:3]), np.linalg.norm(start[:3]-target[:3]))

    def test_damping_reduces_bond_strain_with_an_attached_constrained_atom(self):
        system = mm.System()
        for mass in (12., 16., 1.):
            system.addParticle(mass)
        spring = mm.HarmonicBondForce()
        spring.addBond(0, 1, .125, 600000.)
        system.addForce(spring)
        system.addConstraint(1, 2, .1)
        integrator = damped_integrator()
        integrator.setConstraintTolerance(1e-9)
        context = mm.Context(system, integrator, mm.Platform.getPlatformByName("Reference"))
        context.setPositions([[0, 0, 0], [.13, 0, 0], [.13, .1, 0]])
        context.setVelocities(np.zeros((3,3)))
        integrator.step(200)
        state = context.getState(positions=True)
        q = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        self.assertAlmostEqual(np.linalg.norm(q[1]-q[0]), .125, places=6)
        self.assertAlmostEqual(np.linalg.norm(q[2]-q[1]), .1, places=8)
