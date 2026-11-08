#!/usr/bin/env python3
import copy
import math
from pathlib import Path
import unittest

import numpy as np
from audit_ewald_reciprocal_delta import calculate, vector_set
from prepare_elongated_ewald_probe import candidate
from validate_postscale_projection_probe import bond_error, compare


class ElongatedEwaldProjectionTest(unittest.TestCase):
    def test_long_axis_vector_set_contains_omitted_axial_modes(self):
        box = np.array([30., 30., 80.])
        old, new = vector_set(7, box), vector_set(15, box)
        self.assertTrue(old < new)
        self.assertNotIn((0, 0, 8), old)
        self.assertIn((0, 0, 8), new)

    def test_single_mode_structure_factor_and_newtons_third_law(self):
        box = np.array([30., 30., 80.])
        xyz = np.array([[0., 0., 0.], [7.5, 0., 0.]])
        charge = np.array([1., -1.])
        alpha = 0.25
        energy, forces = calculate(xyz, charge, box, alpha, {(1, 0, 0)})
        k = 2*math.pi/30
        coulomb = (1 / ((1e-7/1.660538782e-27)/6.02214179e23)) / 7.197589831304046
        expected = 2*(4*math.pi/np.prod(box))*coulomb*math.exp(-k*k/(4*alpha*alpha))/(k*k)
        self.assertAlmostEqual(energy, expected, places=11)
        np.testing.assert_allclose(forces.sum(axis=0), [0, 0, 0], atol=1e-12)
        self.assertGreater(abs(forces[0, 0]), 0)

    def test_candidate_fails_closed_on_changed_anchor(self):
        root = Path(__file__).resolve().parents[2]
        source = (root/'gumol-core/src/energy/global/ewald.rs').read_text()
        altered = candidate(source)
        self.assertIn('let min_length = lengths.max(); // isolated diagnostic', altered)
        with self.assertRaises(ValueError):
            candidate(altered)

    def test_periodic_bond_error_and_matched_state_failures(self):
        box = [3., 3., 3.]
        p = [[2.95, 0, 0], [0.05, 0, 0], [1, 1, 1], [1.1, 1, 1]]
        self.assertLess(bond_error(p, box), 1e-14)
        ref = {'position': [], 'velocity': [], 'force': [], 'box': [], 'pressure': []}
        frames = []
        for step in range(41):
            time = step*0.001
            ref['position'].append([time, *np.ravel(p)])
            ref['velocity'].append([time, *([0.0]*12)])
            ref['force'].append([time, *([0.0]*12)])
            ref['box'].append([time, *box, 0, 0, 0])
            ref['pressure'].append([time, *([0.0]*9)])
            frames.append({'step': step, 'time_ps': time, 'positions_nm': p, 'box_nm': box,
                           'velocities_nm_ps': [[0,0,0]]*4, 'forces_kj_mol_nm': [[0,0,0]]*4,
                           'pressure_bar': [[0,0,0]]*3, 'applied_scale': np.eye(3).tolist()})
        ref = {key: np.array(value) for key,value in ref.items()}
        data = {'schema_version': 1, 'dt_fs': 1., 'mode': 'projected', 'frames': frames}
        self.assertEqual(compare(data, ref, 1., 'projected')['status'], 'passed')
        broken = copy.deepcopy(data)
        broken['frames'][1]['pressure_bar'][0][0] = 0.1
        result = compare(broken, ref, 1., 'projected')
        self.assertEqual(result['status'], 'failed')
        self.assertEqual(result['first_failure']['pressure_bar']['step'], 1)


if __name__ == '__main__':
    unittest.main()
