"""Checks for settings auditing and corruption detection in the pressure comparison."""
import unittest

import numpy as np

import validate_hydrogen_branch_gmx_settings as pressure


class PressureSettings(unittest.TestCase):
    def test_settings_check_rejects_wrong_missing_and_duplicate_values(self):
        settings = pressure.mdp(1.)
        verified = pressure.check_processed(settings, 1.)
        self.assertEqual(verified['ref-p'], '110 90')
        for altered in (settings.replace('ref-p = 110 90', 'ref-p = 110 80'),
                        settings.replace('lincs-order = 8\n', ''),
                        settings + '\ndt = 0.001\n'):
            with self.assertRaises(ValueError):
                pressure.check_processed(altered, 1.)

    def test_fixture_has_periodic_crossing_and_five_finite_atoms(self):
        for cell in (0, 1):
            lines = pressure.fixture(cell).splitlines()
            self.assertEqual(lines[1], '5')
            values = np.array([[float(v) for v in line[20:].split()] for line in lines[2:7]])
            box = np.array([float(v) for v in lines[7].split()])
            self.assertEqual(values.shape, (5, 6))
            self.assertTrue(np.isfinite(values).all())
            self.assertLess(values[0, 0], box[0])
            self.assertGreater(values[1, 0], box[0])

    def test_comparator_rejects_nonfinite_and_unrecorded_cell_scale(self):
        data = {'schema_version': 1, 'dt_fs': 1., 'frames': []}
        for step in range(101):
            data['frames'].append({'step': step, 'positions_nm': np.zeros((5, 3)).tolist(),
                'velocities_nm_ps': np.zeros((5, 3)).tolist(), 'forces_kj_mol_nm': np.zeros((5, 3)).tolist(),
                'box_nm': [3., 3., 3.], 'pressure_bar': np.zeros((3, 3)).tolist(),
                'position_virial_kj_mol': np.zeros((3, 3)).tolist(), 'applied_scale': np.eye(3).tolist()})
        times = np.arange(11)*.01
        refs = {name: np.column_stack((times, np.zeros((11, columns-1)))) for name, columns in
                [('position', 16), ('velocity', 16), ('force', 16), ('box', 7), ('pressure', 10)]}
        refs['box'][:, 1:4] = 3.
        data['frames'][1]['box_nm'][0] = 3.1
        with self.assertRaisesRegex(ValueError, 'recorded scale'):
            pressure.compare(data, refs, np.array([3., 3., 3.]), 1.)
        data['frames'][1]['box_nm'][0] = 3.
        data['frames'][1]['velocities_nm_ps'][0][0] = float('nan')
        with self.assertRaisesRegex(ValueError, 'invalid Gumol'):
            pressure.compare(data, refs, np.array([3., 3., 3.]), 1.)


if __name__ == '__main__':
    unittest.main()
