import unittest
import numpy as np
from validate_phase02_csvr_water_phase import check_sensitivity, compare, fit_scale


def fixture():
    positions=np.array([[1.2,1.1,1.3],[1.3,1.1,1.3],[1.2,1.2,1.3],[1.55,1.26,1.27]])
    velocities=np.zeros((4,3)); velocities[3,0]=-0.012
    forces=np.zeros((4,3)); forces[3,0]=1.2
    start={'positions_nm':positions.tolist(),'velocities_nm_ps':velocities.tolist(),'forces_kj_mol_nm':forces.tolist()}
    dt=0.002; scale=1.7; cell_ratio=0.9998
    final=cell_ratio*(1.55+dt*(scale*velocities[3,0]+0.5*dt*forces[3,0]/12.))
    ref={'position':np.zeros((2,13)), 'velocity':np.zeros((2,13)), 'force':np.zeros((2,13)),
         'box':np.zeros((2,7)), 'pressure':np.zeros((2,10))}
    ref['position'][1,10]=final
    ref['box'][0,1:4]=3.; ref['box'][1,1:4]=3.*cell_ratio
    return start,ref,scale


class CsvrWaterPhaseChecks(unittest.TestCase):
    def test_probe_scale_recovered_and_degenerate_velocity_rejected(self):
        start,ref,expected=fixture()
        self.assertAlmostEqual(fit_scale(start,ref,2.),expected,places=9)
        start['velocities_nm_ps'][3][0]=0.
        with self.assertRaisesRegex(ValueError,'insensitive'):
            fit_scale(start,ref,2.)

    def test_fit_coordinate_is_excluded_but_held_out_values_are_checked(self):
        _,ref,_=fixture()
        ref['position'][:,:]=0.; ref['box'][:,1:4]=3.
        frames=[]
        for step in range(2):
            frames.append({'step':step,'time_ps':step*0.002,'positions_nm':np.zeros((4,3)).tolist(),
                           'velocities_nm_ps':np.zeros((4,3)).tolist(), 'forces_kj_mol_nm':np.zeros((4,3)).tolist(),
                           'box_nm':[3.,3.,3.]})
        frames[0]['pressure_bar']=np.zeros((3,3)).tolist()
        data={'schema_version':1,'dt_fs':2.,'frames':frames}
        data['frames'][1]['positions_nm'][3][0]=0.1
        self.assertEqual(compare(data,ref,2.,True)['status'],'passed')
        self.assertEqual(compare(data,ref,2.,False)['status'],'failed')
        data['frames'][1]['positions_nm'][0][1]=0.001
        self.assertEqual(compare(data,ref,2.,True)['status'],'failed')
        data['frames'][1]['positions_nm'][0][1]=0.
        data['frames'][0]['pressure_bar'][0][0]=0.006
        self.assertEqual(compare(data,ref,2.,True)['status'],'failed')

    def test_sensitivity_requires_one_case_with_both_effects(self):
        control={'seed':None,'fitted_scale':1.,'pressure_change_bar':0.,'final_force_change_kj_mol_nm':0.}
        cases=[control]+[{'seed':i,'fitted_scale':1.1,'pressure_change_bar':0.,'final_force_change_kj_mol_nm':0.} for i in range(8)]
        cases[1]['pressure_change_bar']=0.1
        cases[2]['final_force_change_kj_mol_nm']=0.1
        self.assertFalse(check_sensitivity(cases)[0])
        cases[1]['final_force_change_kj_mol_nm']=0.1
        self.assertTrue(check_sensitivity(cases)[0])

if __name__=='__main__':
    unittest.main()
