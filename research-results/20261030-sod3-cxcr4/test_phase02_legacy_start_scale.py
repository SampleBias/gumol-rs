"""Checks for the prospective legacy timing comparison."""
import copy
import json
from pathlib import Path
import unittest

import validate_phase02_legacy_start_scale as audit


class LegacyStartScaleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = audit.GATE / 'legacy-start-scale-reference.json'
        cls.record = json.loads(path.read_text())
        cls.case = cls.record['cases'][0]

    def test_saved_comparisons_reproduce(self):
        for case in self.record['cases']:
            for label in ('baseline', 'candidate'):
                result = audit.compare(case['gumol'][label], case['gromacs'], case['dt_fs'])
                self.assertEqual(result, case['comparison'][label])

    def test_tampering_fails_or_rejects(self):
        case = self.case
        data = copy.deepcopy(case['gumol']['candidate'])
        data['frames'][3]['positions_nm'][0][0] += .01
        result = audit.compare(data, case['gromacs'], case['dt_fs'])
        self.assertTrue(any(not c['passed'] and c['step'] == 3 and c['quantity'] == 'positions_nm' for c in result['checks']))
        data['frames'][3]['positions_nm'][0][0] = float('nan')
        with self.assertRaises(ValueError):
            audit.compare(data, case['gromacs'], case['dt_fs'])
        data = copy.deepcopy(case['gumol']['candidate'])
        data['frames'][2]['time_ps'] += .001
        with self.assertRaises(ValueError):
            audit.compare(data, case['gromacs'], case['dt_fs'])
        data = copy.deepcopy(case['gumol']['candidate'])
        data['frames'][1]['applied_scale'][0][0] += .001
        with self.assertRaises(ValueError):
            audit.compare(data, case['gromacs'], case['dt_fs'])

    def test_reference_settings(self):
        mdp = audit.mdp(2.)
        for setting in ('dt = 0.002', 'nsteps = 10', 'ref-p = 100 100', 'compressibility = 0.003 0.003', 'tcoupl = no'):
            self.assertIn(setting, mdp)


if __name__ == '__main__':
    unittest.main()
