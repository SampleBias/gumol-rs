import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import phase2_pilot_assessment_waiter as waiter


class AssessmentWaiterTests(unittest.TestCase):
    def test_status_requires_a_completed_handoff(self):
        self.assertEqual(waiter.classify({'status': 'waiting_for_water'}), 'waiting')
        self.assertEqual(waiter.classify({'status': 'running'}), 'waiting')
        self.assertEqual(waiter.classify({'status': 'pilots_completed_equilibration_open',
                                          'stage': 'complete'}), 'ready')
        with self.assertRaisesRegex(ValueError, 'handoff stopped'):
            waiter.classify({'status': 'stopped', 'failure': 'water unresolved'})
        with self.assertRaisesRegex(ValueError, 'unrecognized'):
            waiter.classify({'status': 'pilots_completed_equilibration_open', 'stage': 'running'})

    def test_failed_handoff_never_runs_assessment(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            handoff, logs, output = base/'handoff', base/'logs', base/'assessment'
            handoff.mkdir()
            (handoff/'status.json').write_text(json.dumps({'status': 'stopped', 'failure': 'water unresolved'}))
            with patch.object(sys, 'argv', ['waiter', '--wait-seconds', '0']), \
                    patch.object(waiter, 'HANDOFF', handoff), patch.object(waiter, 'LOGS', logs), \
                    patch.object(waiter, 'OUTPUT', output), patch.object(waiter.subprocess, 'Popen') as popen:
                self.assertEqual(waiter.main(), 1)
                popen.assert_not_called()
            self.assertIn('water unresolved', json.loads((logs/'status.json').read_text())['failure'])
            self.assertFalse(output.exists())

    def test_ready_handoff_records_assessment_manifest(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            handoff, logs, output = base/'handoff', base/'logs', base/'assessment'
            handoff.mkdir()
            (handoff/'status.json').write_text(json.dumps({'status': 'pilots_completed_equilibration_open',
                                                           'stage': 'complete'}))
            def fake_process(_command, **_kwargs):
                output.mkdir()
                (output/'manifest.json').write_text(json.dumps({
                    'status': 'engineering_pilot_assessment_completed_equilibration_open'}))
                return type('Process', (), {'wait': lambda self, timeout: 0})()
            with patch.object(sys, 'argv', ['waiter', '--wait-seconds', '0']), \
                    patch.object(waiter, 'HANDOFF', handoff), patch.object(waiter, 'LOGS', logs), \
                    patch.object(waiter, 'OUTPUT', output), \
                    patch.object(waiter.subprocess, 'Popen', side_effect=fake_process):
                self.assertEqual(waiter.main(), 0)
            self.assertEqual(json.loads((logs/'status.json').read_text())['status'],
                             'assessment_completed_equilibration_open')


if __name__ == '__main__':
    unittest.main()
