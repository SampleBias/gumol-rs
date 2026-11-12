import json
import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import phase2_water_to_membrane as handoff


class HandoffTests(unittest.TestCase):
    def test_absent_or_partially_written_water_is_pending(self):
        with tempfile.TemporaryDirectory() as directory:
            water = Path(directory)
            with patch.object(handoff.pilot, 'WATER', water):
                self.assertFalse(handoff.check_water())
                (water/'finalization-v1').mkdir()
                (water/'manifest.json').write_text('{')
                (water/'finalization-v1/manifest.json').write_text('{')
                self.assertFalse(handoff.check_water())

    def test_unresolved_water_stops_handoff(self):
        with tempfile.TemporaryDirectory() as directory:
            water = Path(directory)
            (water/'finalization-v1').mkdir()
            (water/'manifest.json').write_text(json.dumps({'status': 'matched_water_ensemble_unresolved'}))
            (water/'finalization-v1/manifest.json').write_text(json.dumps({'status': 'final_summary_written'}))
            with patch.object(handoff.pilot, 'WATER', water):
                with self.assertRaisesRegex(ValueError, 'passing water assessment'):
                    handoff.check_water()

    def test_passing_water_requires_matching_final_report_and_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            water = Path(directory)
            (water/'finalization-v1').mkdir()
            manifest = {'status': 'matched_water_engineering_screens_passed_qualification_open',
                        'cases': [{'timestep_fs': dt, 'replica': replica, 'status': 'completed',
                                   'worker_exit_code': 0, 'worker_timed_out': False}
                                  for dt in (1, 2) for replica in (1, 2, 3)],
                        'ensemble_assessment': {str(dt): {'status': 'engineering_screen_passed'}
                                                for dt in (1, 2)}}
            path = water/'manifest.json'
            path.write_text(json.dumps(manifest))
            report = water/'report.md'
            report.write_text('assessment')
            digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
            finalizer = {'status': 'final_summary_written', 'investigation_status': manifest['status'],
                         'investigation_manifest_sha256': digest(path), 'report': str(report),
                         'report_sha256': digest(report)}
            (water/'finalization-v1/manifest.json').write_text(json.dumps(finalizer))
            with patch.object(handoff.pilot, 'WATER', water), patch.object(handoff.pilot, 'FINAL_REPORT', report), \
                    patch.object(handoff.pilot, 'verify_water_outputs') as verify:
                self.assertTrue(handoff.check_water())
                verify.assert_called_once()
                report.write_text('changed')
                with self.assertRaisesRegex(ValueError, 'report differs'):
                    handoff.check_water()

    def test_failed_command_stops_handoff(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(RuntimeError, 'failed with exit code 7'):
                handoff.execute(['sh', '-c', 'exit 7'], Path(directory), 'failure', 5, {})


if __name__ == '__main__':
    unittest.main()
