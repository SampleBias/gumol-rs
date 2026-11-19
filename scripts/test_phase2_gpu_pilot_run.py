import sys
import tempfile
from pathlib import Path
import unittest

import phase2_gpu_pilot_run as runner


class GpuPilotRunnerTests(unittest.TestCase):
    def test_process_failure_and_timeout_are_retained(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            result = runner.execute([sys.executable, '-c', 'raise SystemExit(7)'],
                                    root / 'out1', root / 'err1', 2)
            self.assertEqual(result['exit_code'], 7)
            self.assertFalse(result['timed_out'])
            result = runner.execute([sys.executable, '-c', 'import time; time.sleep(10)'],
                                    root / 'out2', root / 'err2', 0.1)
            self.assertTrue(result['timed_out'])
            self.assertNotEqual(result['exit_code'], 0)

    def test_evidence_files_are_not_overwritten(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'record.json'
            runner.write_new(path, {'status': 'first'})
            with self.assertRaises(FileExistsError):
                runner.write_new(path, {'status': 'second'})
            self.assertIn('first', path.read_text())


if __name__ == '__main__':
    unittest.main()
