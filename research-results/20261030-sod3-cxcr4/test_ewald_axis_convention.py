#!/usr/bin/env python3
import unittest

import numpy as np
from audit_ewald_axis_vectors import canonical
from evaluate_postscale_convention import BOX, STEP, closed_projection, initial, ledger, whole
from validate_ewald_axis_permutations import analytic, reciprocal_half_indices, within


class AxisAndConventionTest(unittest.TestCase):
    def test_complete_half_lattice_and_sign_canonicalization(self):
        vectors=reciprocal_half_indices(3)
        self.assertEqual(len(vectors),(7**3-1)//2)
        rows={tuple(int(x) for x in row) for row in vectors}
        self.assertNotIn((0,0,0),rows)
        self.assertTrue(all(tuple(-x for x in row) not in rows for row in rows))
        self.assertEqual(canonical({(0,-1,2)},[0,1,2]),{(0,1,-2)})

    def test_analytic_force_is_energy_gradient(self):
        box=np.array([31.,33.,80.])
        xyz=np.array([[4.,7.,15.],[7.,8.,19.]])
        indices=reciprocal_half_indices(4)
        energy,forces=analytic(xyz,box,0.25,indices)
        self.assertTrue(np.isfinite(energy))
        eps=1e-5
        for atom in range(2):
            for axis in range(3):
                plus=xyz.copy();minus=xyz.copy()
                plus[atom,axis]+=eps;minus[atom,axis]-=eps
                ep,_=analytic(plus,box,0.25,indices)
                em,_=analytic(minus,box,0.25,indices)
                self.assertAlmostEqual(forces[atom,axis],-(ep-em)/(2*eps)*10,places=6)
        np.testing.assert_allclose(forces.sum(axis=0),[0,0,0],atol=1e-10)

    def test_comparison_rejects_half_charge_control(self):
        expected=np.array([[2.,-1.,3.],[-2.,1.,-3.]])
        result=within(-20.,expected*.25,-80.,expected)
        self.assertFalse(result['energy_passed'])
        self.assertFalse(result['force_passed'])

    def test_periodic_images_and_ledger_momentum_identity(self):
        masses=np.array([12.,1.])
        q,v=initial(masses,[-.06,.08,0.])
        rebuilt=whole(np.mod(q,BOX),BOX)
        np.testing.assert_allclose(rebuilt,q,atol=1e-12)
        scale=np.array([.98,1.01,1.003])
        affine=rebuilt*scale
        newq,newv,vstar=closed_projection(affine,v,masses,STEP)
        jpos,jvel,pressure=ledger(affine,newq,v,newv,vstar,masses,STEP,BOX*scale)
        np.testing.assert_allclose(jpos+jvel,masses[:,None]*(newv-v),atol=1e-12)
        np.testing.assert_allclose(pressure,pressure.T,atol=1e-14)
        with self.assertRaises(ValueError):
            whole(np.array([[0.,0.,0.],[BOX[0]/2,0.,0.]]),BOX)


if __name__=='__main__':
    unittest.main()
