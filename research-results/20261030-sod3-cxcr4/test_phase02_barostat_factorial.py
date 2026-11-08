"""Recheck factorial contrasts, reference comparisons and malformed data."""
import copy
import difflib
import json
from pathlib import Path
import unittest

import numpy as np
import prepare_phase02_barostat_factorial as prepare
import validate_phase02_barostat_factorial as audit


class FactorialComparisonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record = json.loads((audit.GATE/'barostat-factorial-reference.json').read_text())

    def test_saved_comparisons_and_controls_reproduce(self):
        self.assertEqual(self.record['status'], 'passed')
        for case in self.record['cases']:
            self.assertEqual(audit.factor_checks(case['arms']), case['factor_checks'])
            for mode in audit.MODES:
                key = '_'.join(mode)
                self.assertEqual(audit.compare(case['arms'][key], case['gromacs'], case['dt_fs'], mode), case['comparison'][key])

    def test_virial_feedback_difference_has_declared_form(self):
        # kJ/mol/nm^3 to bar, using the units in the saved matrices.
        conversion = 16.60538783
        for case in self.record['cases']:
            on = case['arms']['on_late']['frames'][0]
            off = case['arms']['off_late']['frames'][0]
            delta = np.asarray(on['pressure_bar']) - np.asarray(off['pressure_bar'])
            impulse = 2 * np.asarray(on['position_virial_kj_mol']) * conversion / np.prod(on['box_nm'])
            np.testing.assert_allclose(delta, impulse, atol=1e-8, rtol=1e-6)

    def test_rejects_corruption_and_changes_in_arm_identity(self):
        case = self.record['cases'][0]
        data = copy.deepcopy(case['arms']['on_late'])
        data['frames'][3]['positions_nm'][0][0] = float('nan')
        with self.assertRaises(ValueError):
            audit.compare(data, case['gromacs'], case['dt_fs'], ('on', 'late'))
        data = copy.deepcopy(case['arms']['on_late'])
        data['frames'][1]['time_ps'] += 0.001
        with self.assertRaises(ValueError):
            audit.compare(data, case['gromacs'], case['dt_fs'], ('on', 'late'))
        data = copy.deepcopy(case['arms']['on_late'])
        data['order'] = 'early'
        with self.assertRaises(ValueError):
            audit.compare(data, case['gromacs'], case['dt_fs'], ('on', 'late'))
        arms = copy.deepcopy(case['arms'])
        arms['on_early']['frames'][0]['pressure_bar'][0][0] += 0.1
        with self.assertRaises(ValueError):
            audit.factor_checks(arms)

    def test_experiment_patch_matches_generator(self):
        original = (audit.ROOT/prepare.REL).read_text()
        modified = prepare.factorial_source(original)
        patch = ''.join(difflib.unified_diff(original.splitlines(True), modified.splitlines(True), fromfile='a/'+str(prepare.REL), tofile='b/'+str(prepare.REL)))
        self.assertEqual(patch, audit.PATCH.read_text())
        self.assertIn('self.advance(system, None, true, false)', modified)
        with self.assertRaises(ValueError):
            prepare.factorial_source(original.replace('        let volume = system.volume();\n', '', 1))


if __name__ == '__main__':
    unittest.main()
