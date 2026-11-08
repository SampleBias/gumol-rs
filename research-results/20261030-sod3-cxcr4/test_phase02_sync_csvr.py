import copy
import unittest
import numpy as np
from validate_phase02_sync_csvr import summarize, validate_sample


def samples():
    return {'positions_nm':np.zeros((3,4,3)), 'velocities_nm_ps':np.zeros((3,4,3)),
            'forces_kj_mol_nm':np.zeros((3,4,3)), 'box_nm':np.full((3,3),3.),
            'pressure_bar':np.zeros((3,3,3)), 'kinetic_kj_mol':np.zeros(3)}


class SyncCsvrReferenceChecks(unittest.TestCase):
    def test_equal_ensembles_pass_but_velocity_or_pressure_shift_fails(self):
        first=[samples() for _ in range(64)]
        second=copy.deepcopy(first)
        self.assertEqual(summarize(first,second,np.zeros((4,3)))['status'],'passed')
        for case in second:
            case['velocities_nm_ps'][2,0,0]=0.021
        result=summarize(first,second,np.zeros((4,3)))
        self.assertEqual(result['status'],'failed')
        self.assertTrue(any(not check['passed'] and check['quantity']=='velocities_nm_ps' for check in result['checks']))
        second=copy.deepcopy(first)
        for case in second:
            case['pressure_bar'][1,2,2]=0.76
        self.assertEqual(summarize(first,second,np.zeros((4,3)))['status'],'failed')

    def test_ambiguous_images_and_nonfinite_data_fail(self):
        first=[samples() for _ in range(64)]
        second=copy.deepcopy(first)
        second[0]['positions_nm'][1,0,0]=0.8
        with self.assertRaisesRegex(ValueError,'ambiguous'):
            summarize(first,second,np.zeros((4,3)))
        second=copy.deepcopy(first)
        second[0]['kinetic_kj_mol'][0]=float('nan')
        with self.assertRaisesRegex(ValueError,'non-finite'):
            summarize(first,second,np.zeros((4,3)))

    def test_frame_schedule_is_strict(self):
        def frame(step):
            return {'step':step,'time_ps':step/1000.,'kinetic_kj_mol':1.,
                    'positions_nm':np.zeros((4,3)).tolist(),
                    'velocities_nm_ps':np.zeros((4,3)).tolist(),
                    'forces_kj_mol_nm':np.ones((4,3)).tolist(),
                    'box_nm':[3.-0.0001*step,3.,3.],
                    'pressure_bar':np.zeros((3,3)).tolist(),
                    'position_virial_kj_mol':np.zeros((3,3)).tolist(),
                    'applied_scale':np.eye(3).tolist()}
        data={'schema_version':1,'dt_fs':1.,'seed':5001,'frames':[frame(n) for n in (0,50,100)]}
        validate_sample(data,1.,5001)
        data['frames'][1]['time_ps']=0.052
        with self.assertRaises(ValueError):
            validate_sample(data,1.,5001)

if __name__=='__main__':
    unittest.main()
