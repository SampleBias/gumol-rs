import copy
import unittest

import phase2_current_build_water_control as control


def example():
    checkpoint = {'step': 100, 'positions_nm': [[0.0, 1.0, 2.0]],
                  'forces_kj_mol_nm': [[3.0, 4.0, 5.0]], 'box_nm': [3.0, 3.0, 3.0],
                  'energy_kj_mol': 9.0}
    sample = {'step': 50, 'time_ps': 0.05, 'temperature_k': 300.0,
              'kinetic_kj_mol': 1.0, 'potential_kj_mol': 2.0, 'volume_nm3': 3.0}
    return ({'accepted_trials': 4, 'checkpoints': [checkpoint]}, [sample], {}, 1.0)


class ComparisonTests(unittest.TestCase):
    def test_rejects_force_error_nonfinite_and_changed_trial_count(self):
        baseline = example()
        candidate = copy.deepcopy(baseline)
        control.compare_cases(baseline, candidate)
        candidate[0]['checkpoints'][0]['forces_kj_mol_nm'][0][1] += 0.01
        with self.assertRaises(ValueError):
            control.compare_cases(baseline, candidate)
        candidate = copy.deepcopy(baseline)
        candidate[1][0]['temperature_k'] = float('nan')
        with self.assertRaises(ValueError):
            control.compare_cases(baseline, candidate)
        candidate = copy.deepcopy(baseline)
        candidate[0]['accepted_trials'] += 1
        with self.assertRaises(ValueError):
            control.compare_cases(baseline, candidate)

    def test_rejects_shape_mismatch(self):
        with self.assertRaises(ValueError):
            control.compare_numbers([1.0], [1.0, 2.0], 0.0, 'shape')


if __name__ == '__main__':
    unittest.main()
