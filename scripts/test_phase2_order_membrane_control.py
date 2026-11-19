import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import phase2_order_membrane_control as control


class ConditionalChecks(unittest.TestCase):
    def run_case(self, fail_decision=False, change_mesh=False):
        protocol = {
            'criteria': {'mesh_force_absolute_kj_mol_nm': 0.001, 'mesh_force_relative': 0.00001,
                         'mesh_energy_absolute_kj_mol': 0.001, 'mesh_energy_relative': 0.000001,
                         'cost_absolute': 0.001},
            'resources': {'wall_limit_seconds_per_native': 1, 'wall_limit_seconds_per_reference': 1,
                          'address_limit_bytes': 1},
        }

        def fake_run(_command, directory, *_args, **_kwargs):
            directory.mkdir()
            if directory.name == 'native':
                (directory/'capture.json').write_text(json.dumps(
                    {'completed_steps': 8, 'trials': [{'step': n} for n in range(1, 9)]}))
                return None
            checks = []
            for step in range(1, 9):
                force = np.array([1.0 + (0.1 if change_mesh and directory.name == 'coarse' else 0.0)])
                np.savez_compressed(directory/f'force-{step}.npz', forces=force)
                checks.append({'step': step, 'energy_change': 1.0, 'force_failures': 0,
                               'energy_change_error': 0.0, 'energy_change_limit': 0.01,
                               'cost_error': 0.0, 'decision_matches': not (fail_decision and step == 4)})
            return {'checks': checks, 'accepted': 4, 'proposal_axes': ['lateral', 'normal']}

        with tempfile.TemporaryDirectory() as tmp, patch.object(control, 'run', side_effect=fake_run), \
             patch.object(control.phase2, 'verify_history', return_value={'status': 'passed'}):
            return control.conditional_case('popc', Path(tmp)/'case', Path('/binary'),
                                            Path('/top'), Path('/coords'), Path('/frame'), 1000, protocol)

    def test_accepts_complete_matching_control(self):
        self.assertTrue(self.run_case()['passed'])

    def test_rejects_wrong_decision_and_unconverged_mesh(self):
        self.assertFalse(self.run_case(fail_decision=True)['passed'])
        self.assertFalse(self.run_case(change_mesh=True)['passed'])


class RestartChecks(unittest.TestCase):
    def run_case(self, bad_position=False, accepted_fifth=False):
        resources = {'wall_limit_seconds_per_case': 1, 'address_limit_bytes': 1}
        limits = {'position_max_abs_nm': 1e-4, 'velocity_max_abs_nm_ps': 1e-2,
                  'box_max_abs_nm': 1e-8, 'constraint_relative': 1e-4}
        state = {'positions_nm': [[0.0, 0.0, 0.0]], 'velocities_nm_ps': [[0.0, 0.0, 0.0]],
                 'box_nm': [3.0, 3.0, 3.0]}
        trials = [{'step': n, 'accepted': accepted_fifth if n == 5 else True,
                   'state': state} for n in range(1, 9)]

        def fake_run(_command, directory, *_args, **_kwargs):
            directory.mkdir()
            if directory.name == 'native':
                value = {'constraints': 3, 'trials': trials}
            else:
                rows = [dict(state, step=n, constraint_count=3, constraint_error=1e-10)
                        for n in range(1, 9)]
                if bad_position:
                    rows[-1] = dict(rows[-1], positions_nm=[[0.01, 0.0, 0.0]])
                value = {'split_step': 5, 'completed_steps': 8, 'states': rows}
            (directory/'capture.json').write_text(json.dumps(value))

        with tempfile.TemporaryDirectory() as tmp, patch.object(control, 'run', side_effect=fake_run), \
             patch.object(control.phase2, 'verify_history', return_value={'status': 'passed'}), \
             patch.object(control.phase2, 'sha', return_value='a'*64), \
             patch.object(control.compare, 'compare_capture', return_value={'maxima': {}}):
            baseline = Path(tmp)/'baseline.json'
            baseline.write_text('{}')
            return control.trajectory_restart('popc', Path(tmp)/'case',
                {'trajectory': Path('/trajectory'), 'restart': Path('/restart')},
                Path('/top'), Path('/coords'), Path('/frame'), 1000, baseline, {},
                {'resources': resources, 'limits': limits})

    def test_split_matches_uninterrupted(self):
        self.assertTrue(self.run_case()['passed'])

    def test_rejects_state_difference_and_wrong_split(self):
        self.assertFalse(self.run_case(bad_position=True)['passed'])
        with self.assertRaisesRegex(ValueError, 'rejected fifth'):
            self.run_case(accepted_fifth=True)


if __name__ == '__main__':
    unittest.main()
