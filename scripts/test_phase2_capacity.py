import copy
import unittest
import numpy as np
from phase2_membrane_capacity import validate_capture


class CapacityCaptureTests(unittest.TestCase):
    def test_single_backend_also_rejects_invalid_state_and_timings(self):
        valid={'schema_version':1,'status':'capacity_measurement_only','atoms':30976,'steps':10,
            'positions_nm':np.zeros((30976,3)),'forces_kj_mol_nm':np.zeros((30976,3)),
            'box_nm':[6,6,8],'energy_kj_mol':-100.,'force_seconds':[1.]*5,'step_seconds':[1.]*10}
        validate_capture(valid,10)
        for key,value in [('steps',True),('steps',9),('forces_kj_mol_nm',np.zeros((30975,3))),
                          ('positions_nm',np.full((30976,3),np.nan)),('energy_kj_mol',float('nan')),
                          ('box_nm',[0,6,8]),('step_seconds',[-1.]*10),('force_seconds',[1.]*4)]:
            changed=copy.deepcopy(valid);changed[key]=value
            with self.subTest(key=key),self.assertRaises(ValueError):validate_capture(changed,10)


if __name__=='__main__':unittest.main()
