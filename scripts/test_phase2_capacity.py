import copy
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np
from phase2_membrane_capacity import validate_capture


class CapacityCaptureTests(unittest.TestCase):
    def test_100_step_capture_must_have_every_timing(self):
        capture={'schema_version':1,'status':'capacity_measurement_only','atoms':30976,'steps':100,
                 'positions_nm':np.zeros((30976,3)),'forces_kj_mol_nm':np.zeros((30976,3)),
                 'box_nm':[6,6,8],'energy_kj_mol':-100.,'force_seconds':[1.]*5,'step_seconds':[1.]*100}
        validate_capture(capture,100)
        capture['step_seconds'].pop()
        with self.assertRaises(ValueError):validate_capture(capture,100)

    def test_longer_measurement_requires_an_accepted_preparation(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory); output=root/'output'
            command=[sys.executable,str(Path(__file__).with_name('phase2_membrane_capacity.py')),
                     '--topology',str(root/'topology'),'--coordinates',str(root/'coordinates'),
                     '--binary',str(root/'binary'),'--output',str(output),'--backend','cpu',
                     '--host-load-note','test','--steps','100']
            result=subprocess.run(command,capture_output=True,text=True,check=False)
            self.assertNotEqual(result.returncode,0)
            report=json.loads((output/'manifest.json').read_text())
            self.assertEqual(report['status'],'failed')
            self.assertIn('step override requires an accepted preparation',report['failure'])

    def test_resource_followup_rejects_changed_prior_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory); output=root/'output'; topology=root/'topology'; coords=root/'coordinates'
            topology.write_bytes(b'topology'); coords.write_bytes(b'coordinates')
            digest=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
            prep=root/'prep.json'; prep.write_text(json.dumps({'status':'constrained_minimization_screens_passed',
                'measurements':{'candidate_coordinates_sha256':digest(coords)},'input_sha256':{str(topology):digest(topology)}}))
            protocol=root/'protocol.json'; protocol.write_text(json.dumps({'steps':100,'cpu_address_space_limit_bytes':4*1024**3,
                'wall_limit_seconds_per_backend':1200,'backend_order':['gpu','cpu'],'prior_failure_manifest_sha256':'0'*64}))
            command=[sys.executable,str(Path(__file__).with_name('phase2_membrane_capacity.py')),
                     '--topology',str(topology),'--coordinates',str(coords),'--preparation',str(prep),
                     '--binary',str(root/'binary'),'--output',str(output),'--backend','both',
                     '--host-load-note','test','--steps','100','--resource-followup',str(protocol)]
            result=subprocess.run(command,capture_output=True,text=True,check=False)
            self.assertNotEqual(result.returncode,0)
            report=json.loads((output/'manifest.json').read_text())
            self.assertIn('prior failure',report['failure'])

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
