import copy
import json
from pathlib import Path
import tempfile
import unittest

import phase2
import phase2_npt_membrane_pilot as pilot


class PilotGateTests(unittest.TestCase):
    def setUp(self):
        self.status = 'matched_water_engineering_screens_passed_qualification_open'
        self.water = {'status': self.status,
                      'cases': [{'timestep_fs': dt, 'replica': replica, 'status': 'completed',
                                 'worker_exit_code': 0, 'worker_timed_out': False}
                                for dt in (1, 2) for replica in (1, 2, 3)],
                      'ensemble_assessment': {str(dt): {'status': 'engineering_screen_passed'} for dt in (1, 2)}}
        self.finalizer = {'status': 'final_summary_written', 'investigation_status': self.status,
                          'investigation_manifest_sha256': 'a'*64}

    def test_requires_six_complete_cases_and_both_original_screens(self):
        pilot.validate_water_assessment(self.water, self.finalizer, 'a'*64)
        incomplete = copy.deepcopy(self.water)
        incomplete['cases'].pop()
        with self.assertRaises(ValueError):
            pilot.validate_water_assessment(incomplete, self.finalizer, 'a'*64)
        unresolved = copy.deepcopy(self.water)
        unresolved['ensemble_assessment']['2']['status'] = 'unresolved'
        with self.assertRaises(ValueError):
            pilot.validate_water_assessment(unresolved, self.finalizer, 'a'*64)
        with self.assertRaises(ValueError):
            pilot.validate_water_assessment(self.water, self.finalizer, 'b'*64)

    def test_frozen_settings_reject_silent_changes(self):
        protocol = phase2.load_json(pilot.PROTOCOL.read_text())
        pilot.validate_settings(protocol)
        protocol['pressure_interval_steps'] = 25
        with self.assertRaises(ValueError):
            pilot.validate_settings(protocol)

    def test_combine_removes_only_repeated_boundary(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root/'frames-1.jsonl').write_text('first\nboundary\n')
            (root/'frames-2.jsonl').write_text('boundary\nlast\n')
            pilot.combine_frames(root, root/'combined.jsonl')
            self.assertEqual((root/'combined.jsonl').read_text(), 'first\nboundary\nlast\n')
            with self.assertRaises(FileExistsError):
                pilot.combine_frames(root, root/'combined.jsonl')


if __name__ == '__main__':
    unittest.main()
