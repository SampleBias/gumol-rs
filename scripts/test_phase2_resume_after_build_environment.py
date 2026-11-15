import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import phase2_resume_after_build_environment as resume


class ResumeAfterBuildEnvironmentTests(unittest.TestCase):
    def prepare(self, base):
        failed, output, water = base/'failed', base/'output', base/'water'
        failed.mkdir()
        water.mkdir()
        (failed/'status.json').write_text(json.dumps({'status': 'stopped',
                                                     'failure': 'sim failed with exit code 101; see logs'}))
        (failed/'sim.stderr').write_text('failed to execute command: No such file or directory\n'
                                         'is `cmake` not installed?\n')
        (water/'manifest.json').write_text('{}')
        return failed, output, water

    def test_missing_cmake_does_not_create_output(self):
        with tempfile.TemporaryDirectory() as directory:
            failed, output, water = self.prepare(Path(directory))
            with patch.object(resume, 'FAILED', failed), patch.object(resume, 'OUTPUT', output), \
                    patch.object(resume.recovered.recovery, 'RUN', water), \
                    patch.object(resume.pilot, 'WATER'), patch.object(resume.pilot, 'FINAL_REPORT'), \
                    patch.object(resume.handoff, 'check_water', return_value=True), \
                    patch.object(resume.pilot, 'check_integrated_source'), \
                    patch.object(resume.shutil, 'which', return_value=None):
                with self.assertRaisesRegex(ValueError, 'CMake'):
                    resume.main()
            self.assertFalse(output.exists())

    def test_all_checks_precede_pilots_and_assessment(self):
        with tempfile.TemporaryDirectory() as directory:
            failed, output, water = self.prepare(Path(directory))
            calls = []
            def execute(_command, name, _timeout, _env):
                calls.append(name)
                if name == 'pilots':
                    path = output/'membrane-pilots'
                    path.mkdir()
                    (path/'manifest.json').write_text(json.dumps({
                        'status': 'bounded_engineering_pilots_completed_equilibration_open'}))
                if name == 'assessment':
                    path = output/'pilot-assessment'
                    path.mkdir()
                    (path/'manifest.json').write_text(json.dumps({
                        'status': 'engineering_pilot_assessment_completed_equilibration_open'}))
            with patch.object(resume, 'FAILED', failed), patch.object(resume, 'OUTPUT', output), \
                    patch.object(resume.recovered.recovery, 'RUN', water), \
                    patch.object(resume.pilot, 'WATER'), patch.object(resume.pilot, 'FINAL_REPORT'), \
                    patch.object(resume.handoff, 'check_water', return_value=True), \
                    patch.object(resume.pilot, 'check_integrated_source'), \
                    patch.object(resume.shutil, 'which', return_value='/test/tool'), \
                    patch.object(resume, 'execute', side_effect=execute):
                self.assertEqual(resume.main(), 0)
            self.assertEqual(calls, ['format', 'sim', 'input', 'cli', 'clippy', 'integration', 'pilots', 'assessment'])
            self.assertEqual(json.loads((output/'status.json').read_text())['status'],
                             'pilot_assessment_completed_equilibration_open')


if __name__ == '__main__':
    unittest.main()
