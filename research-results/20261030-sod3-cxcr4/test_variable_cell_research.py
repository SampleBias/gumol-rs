import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import variable_cell_research as research

class VariableCellResearchTests(unittest.TestCase):
    def test_real_capture_and_integrity_controls(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp) / 'capture'
            pin = research.create(directory)
            result = research.verify(directory, pin)
            self.assertTrue(result['cell_changed'])
            self.assertEqual(result['frames'], 100)
            for wrong in ('0' * 64, ''):
                with self.assertRaises(ValueError):
                    research.verify(directory, wrong)
            with self.assertRaises(FileExistsError):
                research.create(directory)
            for name in ('trajectory.trr', 'trace.json', 'record.json'):
                path = directory / name
                original = path.read_bytes()
                path.write_bytes(original + b' ')
                with self.assertRaises(ValueError):
                    research.verify(directory, pin)
                path.write_bytes(original)
            self.assertEqual(research.verify(directory, pin), result)

    def test_incomplete_attempt_has_no_completed_record(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp) / 'interrupted'
            with patch.object(research, 'run', side_effect=ValueError('injected failure')):
                with self.assertRaisesRegex(ValueError, 'injected failure'):
                    research.create(directory)
            self.assertTrue(directory.is_dir())
            self.assertFalse((directory / 'record.json').exists())
            with self.assertRaises(ValueError):
                research.verify(directory, '0' * 64)

    def test_detects_live_cell_and_scale_disagreement(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp) / 'capture'
            research.create(directory)
            trace = json.loads((directory / 'trace.json').read_bytes())
            decoded = json.loads(research.run([research.DECODER, directory/'trajectory.trr']))
            trace['frames'][20]['box_nm'][0] += 0.01
            with self.assertRaises(ValueError):
                research.compare(trace, decoded)
            trace = json.loads((directory / 'trace.json').read_bytes())
            trace['frames'][20]['applied_scale'][0][0] += 0.01
            with self.assertRaises(ValueError):
                research.compare(trace, decoded)

    def test_sync_failure_after_publication_is_reported(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp) / 'capture'
            original = research.os.fsync
            calls = 0
            def fail_directory_sync(fd):
                nonlocal calls
                calls += 1
                if calls == 3:
                    raise OSError('injected directory sync failure')
                original(fd)
            with patch.object(research.os, 'fsync', side_effect=fail_directory_sync):
                with self.assertRaisesRegex(OSError, 'injected directory sync failure'):
                    research.create(directory)
            record = directory / 'record.json'
            self.assertTrue(record.is_file())
            self.assertTrue(research.verify(directory, research.sha(record.read_bytes()))['cell_changed'])

if __name__ == '__main__':
    unittest.main()
