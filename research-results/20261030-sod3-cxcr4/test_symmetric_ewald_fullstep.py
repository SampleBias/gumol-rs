#!/usr/bin/env python3
import unittest

import numpy as np
from fullstep_pressure_reference import (CELLS, full_step, jacobian, project_positions,
                                         project_velocity, residuals, spec)
from validate_ewald_axis_permutations import reciprocal_half_indices
from validate_symmetric_ewald_heldout import independent_sum


class SymmetricEwaldFullStepTest(unittest.TestCase):
    def test_four_charge_independent_force_is_energy_gradient(self):
        box=np.array([29.,42.,91.])
        xyz=np.array([[4.,8.,15.],[7.,9.,18.],[16.,20.,61.],[22.,29.,30.]])
        indices=reciprocal_half_indices(4)
        _,force=independent_sum(xyz,box,.25,indices)
        eps=1e-5
        for atom in range(4):
            for axis in range(3):
                plus=xyz.copy();minus=xyz.copy();plus[atom,axis]+=eps;minus[atom,axis]-=eps
                ep,_=independent_sum(plus,box,.25,indices)
                em,_=independent_sum(minus,box,.25,indices)
                self.assertAlmostEqual(force[atom,axis],-(ep-em)*10/(2*eps),places=6)
        np.testing.assert_allclose(force.sum(axis=0),0,atol=1e-10)

    def test_rigid_water_projection_is_mass_metric_stationary(self):
        masses,bonds,template,_,_=spec('water')
        trial=template+np.array([[.004,-.001,.002],[-.003,.004,.001],[.001,-.002,-.004]])
        q=project_positions(trial,masses,bonds,template)
        for i,j,length in bonds:
            self.assertAlmostEqual(np.linalg.norm(q[i]-q[j]),length,places=12)
        impulse=(masses[:,None]*(q-trial)).ravel()
        j=jacobian(q,bonds)
        multipliers=np.linalg.lstsq(j.T,impulse,rcond=None)[0]
        np.testing.assert_allclose(j.T@multipliers,impulse,atol=1e-12)
        np.testing.assert_allclose(np.sum(masses[:,None]*(q-trial),axis=0),0,atol=1e-12)

    def test_dense_velocity_projection_preserves_momentum_and_constraints(self):
        masses,bonds,template,_,v=spec('water')
        projected=project_velocity(template,v,masses,bonds)
        np.testing.assert_allclose(jacobian(template,bonds)@projected.ravel(),0,atol=1e-12)
        np.testing.assert_allclose(np.sum(masses[:,None]*(projected-v),axis=0),0,atol=1e-12)
        np.testing.assert_allclose(project_velocity(template,projected,masses,bonds),projected,atol=1e-12)

    def test_full_step_records_impulses_and_one_step_lag(self):
        for molecule in ('dimer','water'):
            masses,bonds,template,force,raw=spec(molecule)
            box=CELLS[0].copy();q=template+np.array([1.,1.,1.])
            v=project_velocity(q,raw,masses,bonds)
            state={'q':q,'v':v,'box':box,'previous_pressure':None}
            first=full_step(state,masses,bonds,template,force,.001,.003)
            np.testing.assert_array_equal(first['scale'],np.ones(3))
            checks=residuals(first,masses,bonds,force,v,.001)
            self.assertLess(checks['momentum_balance_dalton_nm_ps'],1e-9)
            self.assertLess(checks['bond_error_nm'],1e-10)
            second=full_step(first,masses,bonds,template,force,.001,.003)
            self.assertGreater(np.max(np.abs(second['scale']-1)),1e-12)
            disabled=full_step(first,masses,bonds,template,force,.001,0.)
            np.testing.assert_array_equal(disabled['scale'],np.ones(3))


if __name__=='__main__':
    unittest.main()
