import hashlib
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import phase2_membrane_pilot_assessment as assessment


def case_and_audit():
    case = {'system': 'popc', 'steps': 1000, 'pressure_trials': 250, 'accepted_trials': 180,
            'structural_frames': 11, 'equilibration_status': 'not_assessed',
            'maximum_relative_constraint_error': 2e-10, 'process_wall_seconds': 864.0}
    audit = {'status': 'segment_boundaries_verified', 'structural_frame_boundaries_checked': True,
             'pressure_trial_records_checked': True,
             'segments': [{'start_step': start, 'end_step': end,
                           'geometry': {'status': 'passed', 'maximum_relative_error': error},
                           'pressure_trials': {'trials': 125, 'accepted': accepted}}
                          for start, end, error, accepted in [(0, 500, 1e-10, 80), (500, 1000, 2e-10, 100)]]}
    return case, audit, {'exit_code': 0, 'wall_seconds': 864.0}


class PilotAssessmentTests(unittest.TestCase):
    def test_rate_is_from_one_ps_whole_process(self):
        case, audit, process = case_and_audit()
        result = assessment.summarize_case(case, audit, process)
        self.assertAlmostEqual(result['indicative_ns_per_day'], .1)
        self.assertAlmostEqual(result['illustrative_days_per_50ns_replica'], 500.)
        self.assertEqual(result['equilibration_status'], 'not_assessed')

    def test_mismatched_audit_and_bad_time_are_rejected(self):
        case, audit, process = case_and_audit()
        audit['segments'][1]['pressure_trials']['accepted'] = 99
        with self.assertRaisesRegex(ValueError, 'acceptance totals'):
            assessment.summarize_case(case, audit, process)
        case, audit, process = case_and_audit()
        case['process_wall_seconds'] = 0
        with self.assertRaisesRegex(ValueError, 'incomplete'):
            assessment.summarize_case(case, audit, process)
        case, audit, process = case_and_audit()
        case['maximum_relative_constraint_error'] = 1e-10
        with self.assertRaisesRegex(ValueError, 'constraint error'):
            assessment.summarize_case(case, audit, process)

    def test_rejects_changed_files_and_paths_outside_pilot(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            (root/'output').write_bytes(b'correct')
            digest = hashlib.sha256(b'correct').hexdigest()
            assessment.verified_outputs(root, {'output': digest})
            (root/'output').write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError, 'output differs'):
                assessment.verified_outputs(root, {'output': digest})
            with self.assertRaisesRegex(ValueError, 'escapes'):
                assessment.verified_outputs(root, {'../outside': digest})

    def test_complete_fixture_runs_gated_assessment(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory).resolve()
            root, output = base/'pilot', base/'assessment'
            root.mkdir()
            protocol = base/'protocol.json'
            protocol.write_text(json.dumps({'auditor_sha256': 'auditor', 'inspector_binary_sha256': 'inspector'}))
            tops = [base/'full-popc-source/popc-pairs-normalized.prmtop', base/'walp-assembly-1/walp23-popc.prmtop']
            for path in tops:
                path.parent.mkdir()
                path.write_text('synthetic topology')
            sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
            hashes, cases = {}, []
            for name in ('popc', 'walp'):
                directory = root/name
                (directory/'native').mkdir(parents=True)
                (directory/'structure').mkdir()
                case, audit, process = case_and_audit()
                case['system'] = name
                native = directory/'native/manifest.json'
                native.write_text('{}')
                audit.update(manifest_sha256=sha(native), auditor_sha256='auditor', inspector_sha256='inspector')
                (directory/'native/audit.json').write_text(json.dumps(audit))
                (directory/'native/process.json').write_text(json.dumps(process))
                frames = directory/'structural-input.jsonl'
                frames.write_text('synthetic frames')
                csv = directory/'structure/observables.csv'
                csv.write_text('synthetic observations')
                (directory/'structure/manifest.json').write_text(json.dumps({
                    'status': 'descriptive_series_completed', 'frames': 11, 'equilibration_status': 'not_assessed',
                    'observables_sha256': sha(csv), 'input_sha256': {str(frames): sha(frames)}}))
                cases.append(case)
            for path in root.rglob('*'):
                if path.is_file():
                    hashes[str(path.relative_to(root))] = sha(path)
            inputs = {str(protocol): sha(protocol), **{str(path): sha(path) for path in tops}}
            (root/'manifest.json').write_text(json.dumps({
                'status': 'bounded_engineering_pilots_completed_equilibration_open',
                'input_sha256': inputs, 'output_sha256': hashes, 'cases': cases}))
            def fake_run(command, **_kwargs):
                result_dir = Path(command[command.index('--output')+1])
                result_dir.mkdir()
                (result_dir/'manifest.json').write_text(json.dumps({
                    'status': 'descriptive_walp_series_completed', 'frames': 11,
                    'equilibration_status': 'not_assessed'}))
                return SimpleNamespace(returncode=0)
            with patch.object(sys, 'argv', ['assessment', '--pilot', str(root), '--output', str(output)]), \
                    patch.object(assessment.pilot, 'BASE', base), \
                    patch.object(assessment.pilot, 'PROTOCOL', protocol), \
                    patch.object(assessment.pilot, 'validate_settings'), \
                    patch.object(assessment.subprocess, 'run', side_effect=fake_run):
                self.assertEqual(assessment.main(), 0)
            report = json.loads((output/'manifest.json').read_text())
            self.assertEqual(report['status'], 'engineering_pilot_assessment_completed_equilibration_open')
            self.assertEqual({row['system'] for row in report['cases']}, {'popc', 'walp'})


if __name__ == '__main__':
    unittest.main()
