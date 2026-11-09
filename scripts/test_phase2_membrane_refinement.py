import json
from pathlib import Path
import tempfile
import unittest

import phase2
from phase2_refine_membranes import verify_checkpoint


class RefinementInputsTests(unittest.TestCase):
    def fixture(self, root):
        topology=root/'system.prmtop';topology.write_text('topology identity')
        coordinates=root/'stage-4.inpcrd';coordinates.write_text('coordinate identity')
        manifest={'status':'minimization_unresolved','kind':'popc','input_sha256':{str(topology):phase2.sha(topology)}}
        record={'restraint_k':0,'constraint_error':1e-7,'serialized_constraint_error':2e-7,
                'contact':{'distance_nm':.25},'coordinate_sha256':phase2.sha(coordinates)}
        (root/'manifest.json').write_text(json.dumps(manifest))
        (root/'stage-4.json').write_text(json.dumps(record))
        return topology,coordinates,manifest,record

    def test_refinement_requires_closed_unrestrained_geometry_and_matching_bytes(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary);topology,coordinates,manifest,record=self.fixture(root)
            self.assertEqual(verify_checkpoint(root,4,topology)[1],coordinates)
            for field,value in [('restraint_k',100),('constraint_error',.01),('serialized_constraint_error',.01),('contact',{'distance_nm':.1})]:
                changed=dict(record);changed[field]=value
                (root/'stage-4.json').write_text(json.dumps(changed))
                with self.assertRaises(ValueError):verify_checkpoint(root,4,topology)
            (root/'stage-4.json').write_text(json.dumps(record))
            coordinates.write_text('altered')
            with self.assertRaises(ValueError):verify_checkpoint(root,4,topology)
            coordinates.write_text('coordinate identity');topology.write_text('altered')
            with self.assertRaises(ValueError):verify_checkpoint(root,4,topology)
            topology.write_text('topology identity');manifest['status']='running'
            (root/'manifest.json').write_text(json.dumps(manifest))
            with self.assertRaises(ValueError):verify_checkpoint(root,4,topology)


if __name__=='__main__':unittest.main()
