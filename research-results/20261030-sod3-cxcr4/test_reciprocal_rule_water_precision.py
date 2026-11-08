#!/usr/bin/env python3
from decimal import Decimal,localcontext
import unittest

import numpy as np
from decimal_water_fullstep_reference import arr,dec,position_project,solve,velocity_project
from fullstep_pressure_reference import project_positions as numpy_positions
from fullstep_pressure_reference import project_velocity as numpy_velocity
from fullstep_pressure_reference import spec
from validate_ewald_axis_permutations import reciprocal_half_indices
from validate_reciprocal_rule import CELLS,direct_sum,frame


class ReciprocalRuleWaterPrecisionTest(unittest.TestCase):
    def test_decimal_solver_and_singular_rejection(self):
        with localcontext() as context:
            context.prec=70
            result=solve([[Decimal(2),Decimal(1)],[Decimal(1),Decimal(3)]],[Decimal(1),Decimal(2)])
            self.assertLess(abs(result[0]-Decimal(1)/5),Decimal('1e-65'))
            self.assertLess(abs(result[1]-Decimal(3)/5),Decimal('1e-65'))
            with self.assertRaises(ValueError):
                solve([[Decimal(1),Decimal(1)],[Decimal(1),Decimal(1)]],[Decimal(1),Decimal(1)])

    def test_decimal_kkt_water_projection_and_velocity(self):
        masses,bonds,template,_,rawv=spec('water')
        trial=template+np.array([[.002,-.001,.001],[-.003,.002,.001],[.001,-.002,-.002]])
        with localcontext() as context:
            context.prec=70
            dm=[dec(x) for x in masses];db=[(i,j,dec(length)) for i,j,length in bonds]
            q,residual,_=position_project(arr(trial),dm,db)
            v=velocity_project(q,arr(rawv),dm,db)
            self.assertLess(residual,Decimal('1e-55'))
        qnp=np.array([[float(x) for x in row] for row in q])
        vnp=np.array([[float(x) for x in row] for row in v])
        np.testing.assert_allclose(qnp,numpy_positions(trial,masses,bonds,template),atol=1e-12,rtol=0)
        np.testing.assert_allclose(vnp,numpy_velocity(qnp,rawv,masses,bonds),atol=1e-12,rtol=0)
        for i,j,length in bonds:
            self.assertAlmostEqual(np.linalg.norm(qnp[i]-qnp[j]),length,places=13)
            self.assertAlmostEqual(float((qnp[i]-qnp[j])@(vnp[i]-vnp[j])),0,places=13)

    def test_six_charge_force_is_energy_gradient(self):
        box=CELLS[0];xyz=frame(box,0);indices=reciprocal_half_indices(4)
        _,force=direct_sum(xyz,box,.3,indices)
        epsilon=1e-5
        for atom in range(6):
            for axis in range(3):
                plus=xyz.copy();minus=xyz.copy();plus[atom,axis]+=epsilon;minus[atom,axis]-=epsilon
                ep,_=direct_sum(plus,box,.3,indices);em,_=direct_sum(minus,box,.3,indices)
                self.assertAlmostEqual(force[atom,axis],-(ep-em)*10/(2*epsilon),places=6)
        np.testing.assert_allclose(force.sum(axis=0),0,atol=1e-10)

    def test_prescribed_pairs_straddle_real_cutoff(self):
        for box in CELLS:
            xyz=frame(box,1)
            self.assertAlmostEqual(np.linalg.norm(xyz[0]-xyz[1]),9.9,places=12)
            self.assertAlmostEqual(np.linalg.norm(xyz[2]-xyz[3]),10.1,places=12)


if __name__=='__main__':
    unittest.main()
