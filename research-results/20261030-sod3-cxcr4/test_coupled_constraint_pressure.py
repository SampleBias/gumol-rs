"""Check general mass-metric projection and mismatch detection."""
import unittest

import numpy as np

from validate_coupled_constraint_pressure import MASSES, TEMPLATE, TOPOLOGIES, position_project, step_errors


class CoupledProjection(unittest.TestCase):
    def test_position_projection_preserves_center_and_all_bonds(self):
        for topology in TOPOLOGIES.values():
            bonds = [(i, j, float(np.float32(np.linalg.norm(TEMPLATE[i]-TEMPLATE[j]))))
                     for i, j in topology]
            trial = TEMPLATE.copy()
            trial[0] += [.01, -.02, .005]
            trial[2] += [-.005, .01, .003]
            projected, residual, _ = position_project(trial, MASSES, bonds)
            self.assertLess(residual, 1e-13)
            self.assertLess(max(abs(np.linalg.norm(projected[i]-projected[j])-length)
                                for i, j, length in bonds), 1e-11)
            np.testing.assert_allclose(MASSES@projected, MASSES@trial, rtol=0, atol=1e-11)

    def test_errors_detect_an_impulse_mismatch(self):
        zero = np.zeros((4, 3))
        moments = {k: np.zeros((3, 3)) for k in ('A', 'D', 'S', 'B')}
        impulses = {k: zero.copy() for k in moments}
        state = {'q': zero, 'v': zero, 'box': np.ones(3), 'pressure': np.zeros((3, 3)),
                 'impulses': impulses, 'moments': moments}
        changed = dict(state, impulses={k: v.copy() for k, v in impulses.items()})
        changed['impulses']['S'][2, 1] = .01
        self.assertGreater(step_errors(state, changed)['impulse_da_nm_ps'], 1e-6)


if __name__ == '__main__':
    unittest.main()
