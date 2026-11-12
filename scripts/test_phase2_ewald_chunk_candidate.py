import copy
import unittest

from phase2_ewald_chunk_candidate import compare_capture


class CandidateComparisonTests(unittest.TestCase):
    def setUp(self):
        self.limits = {'force_abs_kj_mol_nm': 1e-5, 'position_abs_nm': 1e-4,
                       'velocity_abs_nm_ps': .01, 'box_abs_nm': 1e-8,
                       'energy_change_abs_kj_mol': .01, 'energy_change_relative': 1e-5,
                       'cost_abs': .001}
        state = {'positions_nm': [[0., 0., 0.]], 'velocities_nm_ps': [[0., 0., 0.]],
                 'box_nm': [3., 3., 3.]}
        self.capture = {'completed_steps': 1, 'atoms': 1, 'constraints': 1,
                        'initial_forces_kj_mol_nm': [[1., 2., 3.]], 'initial': state,
                        'trials': [{'step': 1, 'accepted': True, 'uniform': .2,
                                    'scale': [1., 1., 1.], 'energy_change_kj_mol': 1.,
                                    'cost': .1, 'state': copy.deepcopy(state)}]}

    def test_identical_capture_passes(self):
        result = compare_capture(self.capture, copy.deepcopy(self.capture), self.limits)
        self.assertEqual(result['initial_force_abs_kj_mol_nm'], 0.)
        self.assertEqual(result['decisions'], [True])

    def test_changed_decision_is_rejected(self):
        changed = copy.deepcopy(self.capture)
        changed['trials'][0]['accepted'] = False
        with self.assertRaises(ValueError):
            compare_capture(changed, self.capture, self.limits)

    def test_bad_force_or_nonfinite_state_is_rejected(self):
        changed = copy.deepcopy(self.capture)
        changed['initial_forces_kj_mol_nm'][0][0] += .1
        with self.assertRaises(ValueError):
            compare_capture(changed, self.capture, self.limits)
        changed = copy.deepcopy(self.capture)
        changed['trials'][0]['state']['positions_nm'][0][0] = float('nan')
        with self.assertRaises(ValueError):
            compare_capture(changed, self.capture, self.limits)


if __name__ == '__main__':
    unittest.main()
