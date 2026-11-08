import copy
import json
import unittest
from audit_phase02_legacy_alignment import INPUT, analyze


class LegacyAlignmentAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=json.loads(INPUT.read_bytes())

    def test_shifted_existing_frames_still_exceed_original_limits(self):
        report=analyze(self.data)
        self.assertEqual(report['status'],'completed')
        self.assertEqual(len(report['cases']),4)
        for case in report['cases']:
            self.assertTrue(all(case['exceeds_original_limits'].values()))
            self.assertTrue(all(not x['same_physical_time'] for x in case['mismatched_time_diagnostic']))

    def test_rejects_nonfinite_or_mislabeled_frames(self):
        changed=copy.deepcopy(self.data)
        changed['result']['cases'][0]['gumol']['frames'][2]['cell_a'][0]=float('nan')
        with self.assertRaises(ValueError):
            analyze(changed)
        changed=copy.deepcopy(self.data)
        changed['result']['cases'][0]['gromacs'][1]['time_ps']=7.
        with self.assertRaises(ValueError):
            analyze(changed)
        changed=copy.deepcopy(self.data)
        changed['status']='passed'
        with self.assertRaises(ValueError):
            analyze(changed)
        changed=copy.deepcopy(self.data)
        changed['result']['cases'][1]['mode']=changed['result']['cases'][0]['mode']
        with self.assertRaises(ValueError):
            analyze(changed)

if __name__=='__main__':
    unittest.main()
