import unittest
import io
import json

import numpy as np

import phase2_membrane_structure_diagnostic as diagnostic
from phase2_membrane_structure_series import rows


class StructureDiagnosticTests(unittest.TestCase):
    def setUp(self):
        self.box = np.array([4., 4., 6.])
        self.positions = np.array([
            [0., 0., 1.], [1., 0., 1.1], [0., 0., 3.], [1., 0., 3.1],
            [3.95, 1., 2.], [.05, 1., 2.],
            [1., 1., 2.], [1., 1., 2.1],
        ])
        self.phosphorus = np.arange(4)
        self.pairs = {'lateral': np.array([[4, 5]]), 'normal': np.array([[6, 7]])}

    def test_periodic_structure_and_tail_order(self):
        leaflets = diagnostic.split_leaflets(self.positions[:4, 2], self.box[2])
        result = diagnostic.measure(self.positions, self.box, self.phosphorus, self.pairs, leaflets)
        self.assertAlmostEqual(result['projected_box_area_per_lipid_nm2'], 8.)
        self.assertAlmostEqual(result['phosphorus_leaflet_separation_nm'], 2.)
        self.assertAlmostEqual(result['signed_ch_order_lateral'], -.5)
        self.assertAlmostEqual(result['signed_ch_order_normal'], 1.)
        self.assertEqual(result['phosphorus_nearer_opposite_leaflet_mean'], 0)

    def test_periodic_translation_preserves_observables(self):
        leaflets = diagnostic.split_leaflets(self.positions[:4, 2], self.box[2])
        original = diagnostic.measure(self.positions, self.box, self.phosphorus, self.pairs, leaflets)
        shifted = (self.positions + np.array([1.1, 2.7, 4.])) % self.box
        moved = diagnostic.measure(shifted, self.box, self.phosphorus, self.pairs, leaflets)
        for name in original:
            self.assertAlmostEqual(original[name], moved[name])

    def test_rejects_odd_lipid_count_and_invalid_bond(self):
        with self.assertRaises(ValueError):
            diagnostic.split_leaflets(np.array([1., 2., 3.]), 6.)
        leaflets = diagnostic.split_leaflets(self.positions[:4, 2], self.box[2])
        broken = self.positions.copy()
        broken[7, 2] += .3
        with self.assertRaises(ValueError):
            diagnostic.measure(broken, self.box, self.phosphorus, self.pairs, leaflets)

    def test_frame_series_rejects_duplicate_time_and_missing_atoms(self):
        frame = {'step': 1, 'time_ps': .001, 'temperature_k': 300.,
                 'positions_nm': [[0., 0., 0.]], 'box_nm': [3., 3., 3.]}
        second = dict(frame, step=2)
        with self.assertRaises(ValueError):
            list(rows(io.StringIO(json.dumps(frame)+'\n'+json.dumps(second)+'\n'), 1))
        with self.assertRaises(ValueError):
            list(rows(io.StringIO(json.dumps(frame)+'\n'), 2))


if __name__ == '__main__':
    unittest.main()
