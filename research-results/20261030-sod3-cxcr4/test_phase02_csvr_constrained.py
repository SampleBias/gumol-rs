import copy
import json
from pathlib import Path
import unittest
from validate_phase02_csvr_constrained import validate
GATE = Path(__file__).parent / 'gates/20261107/phase-02-engine'

class ConstrainedCsvrReferenceTests(unittest.TestCase):
    def setUp(self):
        result = json.loads((GATE/'csvr-constrained-reference.json').read_text())['result']
        self.data = {'schema_version':1, 'dof':10, 'constraints':2, 'integration_steps':100,
                     'cases':[case['case'] for case in result['cases']]}

    def test_recorded_moments_pass(self):
        self.assertEqual(validate(self.data)['status'], 'passed')

    def test_rejects_wrong_moments_and_fixture(self):
        changed = copy.deepcopy(self.data)
        changed['cases'][0]['mean'] += 1.
        self.assertEqual(validate(changed)['status'], 'failed')
        changed = copy.deepcopy(self.data)
        changed['dof'] = 12
        with self.assertRaises(ValueError):
            validate(changed)
        changed = copy.deepcopy(self.data)
        changed['cases'][0]['max_tangent_error'] = float('nan')
        with self.assertRaises(ValueError):
            validate(changed)

if __name__ == '__main__':
    unittest.main()
