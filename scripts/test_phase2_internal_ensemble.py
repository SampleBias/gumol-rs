import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import phase2_internal_ensemble as ensemble


class InternalEnsembleTests(unittest.TestCase):
    def rows(self):
        settings = {'warmup_steps': 100, 'sample_steps': 2000, 'sample_interval': 5, 'temperature_k': 303.15}
        expected_kinetic = .5 * 681 * ensemble.GAS_CONSTANT * settings['temperature_k']
        native, reference = [], []
        for step in range(0, 2101, 5):
            i = step // 5
            kinetic = expected_kinetic + math.sin(i * .13)
            temperature = 2 * kinetic / (681 * ensemble.GAS_CONSTANT)
            potential = -1000.0 + math.sin(i * .17)
            volume = 3.5 + .01 * math.sin(i * .19)
            reference.append({'step': step, 'internal_temperature_681_dof_k': temperature,
                              'potential_kj_mol': potential, 'volume_nm3': volume,
                              'velocity_kinetic_kj_mol': kinetic, 'translation_kinetic_kj_mol': 0.0})
            if step > 100:
                native.append({'step': step, 'temperature_k': temperature, 'potential_kj_mol': potential,
                               'volume_nm3': volume, 'kinetic_kj_mol': kinetic})
        return settings, native, reference

    def test_statistics_use_analysis_window_and_681_degrees(self):
        settings, native, reference = self.rows()
        result = ensemble.statistics(native, reference, settings)
        for key in ('temperature_k', 'potential_kj_mol', 'volume_nm3', 'kinetic_kj_mol'):
            self.assertAlmostEqual(result['gumol'][key]['mean'], result['reference'][key]['mean'])
        expected = sum(r['kinetic_kj_mol'] for r in native) / len(native)
        expected /= .5 * 681 * ensemble.GAS_CONSTANT * settings['temperature_k']
        self.assertAlmostEqual(result['gumol']['kinetic_moment_ratios']['mean'], expected)
        self.assertEqual(result['reference']['kinetic_moment_ratios']['degrees_of_freedom'], 681)

    def test_rejects_missing_or_duplicate_samples_and_invalid_com_fraction(self):
        settings, native, reference = self.rows()
        with self.assertRaises(ValueError):
            ensemble.statistics(native[:-1], reference, settings)
        reference[1]['step'] = reference[0]['step']
        with self.assertRaises(ValueError):
            ensemble.statistics(native, reference, settings)
        self.assertAlmostEqual(ensemble.maximum_com_fraction([
            {'total': 10.0, 'translation_kinetic_kj_mol': 0.001}], 'total'), .0001)
        with self.assertRaises(ValueError):
            ensemble.maximum_com_fraction([{'total': 0.0, 'translation_kinetic_kj_mol': 0.0}], 'total')

    def test_investigation_refuses_to_launch_without_required_pilot_and_closed_refinements(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / 'attempt'
            command = [sys.executable, str(Path(ensemble.__file__)), '--binary', '/missing',
                       '--fixture', '/missing', '--preflight', '/missing', '--pilot', '/missing',
                       '--checkpoint-pilot', '/missing', '--output', str(output)]
            result = subprocess.run(command, text=True, capture_output=True, check=False)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('matching pipeline pilot, both closed refinements and the closed WALP follow-up are required', result.stderr)
            self.assertFalse(output.exists())


if __name__ == '__main__':
    unittest.main()
