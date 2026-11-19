import json
import stat
from pathlib import Path
import sys
import tempfile
import time
import unittest

import phase2_gpu_job_watchdog as watchdog


class GpuJobWatchdogTests(unittest.TestCase):
    def test_success_retains_and_hashes_output(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            command = [sys.executable, '-c',
                       'import os,pathlib; pathlib.Path(os.environ["PHASE2_GPU_ARTIFACT_DIR"], "data").write_text("ok")']
            result = watchdog.run(command, root / 'scratch', root / 'output', 2)
            self.assertEqual(result['status'], 'command_completed')
            self.assertEqual(stat.S_IMODE((root / 'scratch').stat().st_mode), 0o700)
            self.assertEqual(stat.S_IMODE((root / 'output').stat().st_mode), 0o700)
            self.assertEqual((root / 'output/data').read_text(), 'ok')
            self.assertEqual(result['outputs_sha256']['data'], watchdog.digest(root / 'output/data'))
            self.assertEqual(json.loads((root / 'output/watchdog-result.json').read_text()), result)

    def test_timeout_kills_process_group_and_preserves_partial_output(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            grandchild = ('import os,pathlib,time; time.sleep(0.5); '
                          'pathlib.Path(os.environ["PHASE2_GPU_ARTIFACT_DIR"], "late").write_text("bad")')
            code = ('import os,pathlib,subprocess,sys,time; '
                    'p=pathlib.Path(os.environ["PHASE2_GPU_ARTIFACT_DIR"]); '
                    '(p/"partial").write_text("retained"); '
                    f'subprocess.Popen([sys.executable, "-c", {grandchild!r}]); '
                    'time.sleep(10)')
            result = watchdog.run([sys.executable, '-c', code], root / 'scratch', root / 'output', 0.2)
            self.assertEqual(result['status'], 'failed_or_incomplete')
            self.assertTrue(result['timed_out'])
            self.assertEqual((root / 'output/partial').read_text(), 'retained')
            time.sleep(0.6)
            self.assertFalse((root / 'scratch/artifacts/late').exists())

    def test_outer_timeout_stops_nested_pilot_runner_process(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            child = ('import os,pathlib,time; time.sleep(0.5); '
                     'pathlib.Path(os.environ["PHASE2_GPU_ARTIFACT_DIR"], "late").write_text("bad")')
            nested = ('import os,pathlib,sys; '
                      f'sys.path.insert(0, {str(Path(__file__).resolve().parent)!r}); '
                      'from phase2_gpu_pilot_run import execute; '
                      'p=pathlib.Path(os.environ["PHASE2_GPU_ARTIFACT_DIR"]); '
                      f'execute([sys.executable,"-c",{child!r}], p/"out", p/"err", 5)')
            command = [sys.executable, '-c', nested]
            result = watchdog.run(command, root / 'scratch', root / 'output', 0.2)
            self.assertTrue(result['timed_out'])
            time.sleep(0.6)
            self.assertFalse((root / 'scratch/artifacts/late').exists())


if __name__ == '__main__':
    unittest.main()
