import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import openmm as mm
from openmm import unit
from scipy.spatial.transform import Rotation

from condition_membrane import damped_integrator, tangent_forces
from hydration_relaxation import relax_waters, rigid_water_forces
from hydrated_atoms import relax_hydrated_atoms


class ConditioningFollowupTests(unittest.TestCase):
    def test_water_batch_reduces_total_excess_with_a_distant_outlier_still_present(self):
        triangle = np.array([[0., 0., 0.], [.09572, 0., 0.], [-.024, .0927, 0.]])
        water = np.arange(63).reshape(-1, 3)
        start = np.vstack([triangle+[i+.5, .5, .5] for i in range(len(water))])
        target = start + [.005, 0., 0.]
        system = mm.System()
        field = mm.CustomExternalForce("6000*((x-a)^2+(y-b)^2+(z-c)^2)")
        for name in "abc":
            field.addPerParticleParameter(name)
        for atom, point in enumerate(target):
            system.addParticle(16. if atom % 3 == 0 else 1.)
            field.addParticle(atom, point)
        system.addForce(field)
        context = mm.Context(system, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName("Reference"))
        context.setPositions(start)
        result = relax_waters(context, start, np.full(3, 25.), water,
                              {"maximum_tangent_force_atom_norm_kj_mol_nm": 100.,
                               "maximum_per_residue_tangent_force_rms_kj_mol_nm": 25.}, local_batch=True)
        self.assertEqual(result["water_count"], 20)
        self.assertGreater(result["selected_fraction"], 0.)
        selected = [trial[0] for trial in result["fraction_energy_change_normalized_peak"]].index(result["selected_fraction"])
        self.assertLess(result["trial_squared_water_excess"][selected], result["starting_squared_water_excess"])
        self.assertGreater(result["trial_squared_water_excess"][selected], 0.)
        unchanged = np.setdiff1d(water, np.asarray(result["mobile_amber_indices"])-1)
        final = context.getState(positions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        np.testing.assert_array_equal(final[unchanged], start[unchanged])

    def test_hydrated_atom_correction_lowers_energy_and_preserves_water_geometry(self):
        triangle = np.array([[0., 0., 0.], [.09572, 0., 0.], [-.024, .0927, 0.]])
        start = np.vstack((triangle+.4, triangle+1.3, [.65, .4, .4]))
        target = start.copy()
        target[:3, 0] += .005
        target[6, 0] -= .005
        system = mm.System()
        field = mm.CustomExternalForce("6000*((x-a)^2+(y-b)^2+(z-c)^2)")
        for name in "abc":
            field.addPerParticleParameter(name)
        for atom, point in enumerate(target):
            system.addParticle(1. if atom in (1, 2, 4, 5) else 16.)
            field.addParticle(atom, point)
        system.addForce(field)
        water = np.arange(6).reshape(2, 3)
        pairs = np.array([[0, 1], [1, 2], [2, 0], [3, 4], [4, 5], [5, 3]])
        lengths = np.linalg.norm(start[pairs[:, 0]]-start[pairs[:, 1]], axis=1)
        for (a, b), distance in zip(pairs, lengths):
            system.addConstraint(int(a), int(b), distance)
        context = mm.Context(system, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName("Reference"))
        context.setPositions(start)
        result = relax_hydrated_atoms(context, start, np.full(3, 2.), water, pairs,
                                      np.array([0, 0, 0, 1, 1, 1, 2]),
                                      {"maximum_tangent_force_atom_norm_kj_mol_nm": 100.,
                                       "maximum_per_residue_tangent_force_rms_kj_mol_nm": 25.})
        self.assertEqual(result["mobile_amber_atoms"], [7])
        self.assertGreater(result["selected_fraction"], 0.)
        state = context.getState(positions=True, energy=True, forces=True)
        self.assertLess(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole), result["initial_energy_kJ_mol"])
        q = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        np.testing.assert_array_equal(q[3:6], start[3:6])
        np.testing.assert_allclose(np.linalg.norm(q[pairs[:, 0]]-q[pairs[:, 1]], axis=1), lengths, atol=1e-14, rtol=0)
        forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
        self.assertLess(np.linalg.norm(forces[6])/np.sqrt(3), 25.)
        self.assertLess(np.sqrt(np.mean(rigid_water_forces(q[water], forces[water], np.full(3, 2.))[0]**2)), 25.)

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

        # Every negative-x trial moves the first water uphill. Restore the exact input pose.
        context.setPositions(start)
        uphill = SimpleNamespace(x=np.array([-1., 0., 0., 0., 0., 0., 0.]), message="uphill trial")
        with patch("hydration_relaxation.minimize", return_value=uphill):
            rejected = relax_waters(context, start, np.full(3, 2.), np.arange(6).reshape(2,3),
                                    {"maximum_per_residue_tangent_force_rms_kj_mol_nm": 25.,
                                     "maximum_tangent_force_atom_norm_kj_mol_nm": 100.})
        self.assertEqual(rejected["selected_fraction"], 0.)
        state = context.getState(positions=True, energy=True)
        np.testing.assert_array_equal(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer), start)
        self.assertEqual(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
                         rejected["initial_energy_kJ_mol"])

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
