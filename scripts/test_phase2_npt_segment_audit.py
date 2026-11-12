import json
import os
from pathlib import Path
import tempfile
import unittest

import phase2
import phase2_npt_segment_audit as audit


class SegmentAuditTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.inspector = self.root/'inspector'
        self.inspector.write_text('#!/usr/bin/env python3\nimport pathlib,sys\nprint(pathlib.Path(sys.argv[1]).read_text())\n')
        self.inspector.chmod(0o755)
        self.input = 'a'*64
        self.bundle = 'b'*64
        self.manifest_path = self.root/'manifest.json'
        self.manifest = {'schema_version': 1, 'input_sha256': self.input,
                         'input_bundle_sha256': self.bundle, 'inspector_sha256': phase2.sha(self.inspector),
                         'timestep_fs': 1., 'segments': []}
        prior = None
        for index, (start, end) in enumerate(((0, 2), (2, 4)), 1):
            header = {'schema_version': 1, 'kind': 'constraint-history', 'distance_unit': 'angstrom',
                      'initial_step': start, 'atoms': 2, 'constraint_count': 1,
                      'relative_tolerance': 1e-4, 'targets': [[0, 1, 1.]], 'initial_maximum_relative_error': 0.}
            rows = [header] + [{'kind': 'step', 'step': s, 'constraint_count': 1,
                               'maximum_relative_error': 0.} for s in range(start+1, end+1)]
            rows.append({'kind': 'end', 'final_step': end, 'completed_steps': end-start})
            history = self.root/f'history-{index}.jsonl'
            history.write_text(''.join(json.dumps(row)+'\n' for row in rows))
            checkpoint = self.root/f'checkpoint-{index}.json'
            checkpoint.write_text(json.dumps({'schema_version': 1, 'step': end, 'barostat_steps': end,
                'time_fs': float(end), 'atoms': 2, 'input_sha256': self.input, 'input_bundle_sha256': self.bundle,
                'structure_sha256': 'c'*64,
                'constraint_targets_sha256': audit.target_digest(header['targets'])}))
            current = phase2.sha(checkpoint)
            self.manifest['segments'].append({'start_step': start, 'end_step': end,
                'start_checkpoint_sha256': prior,
                'history': {'path': history.name, 'sha256': phase2.sha(history)},
                'checkpoint': {'path': checkpoint.name, 'sha256': current}})
            prior = current
        self.write_manifest()

    def tearDown(self):
        self.temp.cleanup()

    def write_manifest(self):
        self.manifest_path.write_text(json.dumps(self.manifest))

    def test_contiguous_segments_and_checked_boundaries_pass(self):
        result = audit.audit(self.manifest_path, self.inspector)
        self.assertEqual(result['status'], 'segment_boundaries_verified')
        self.assertEqual([s['end_step'] for s in result['segments']], [2, 4])

    def test_rejects_tampered_history(self):
        history = self.root/'history-1.jsonl'
        history.write_text(history.read_text()+'\n')
        with self.assertRaises(ValueError):
            audit.audit(self.manifest_path, self.inspector)

    def test_rejects_broken_checkpoint_lineage(self):
        self.manifest['segments'][1]['start_checkpoint_sha256'] = 'f'*64
        self.write_manifest()
        with self.assertRaisesRegex(ValueError, 'preceding checkpoint'):
            audit.audit(self.manifest_path, self.inspector)

    def test_rejects_target_change_even_with_updated_file_hash(self):
        history = self.root/'history-1.jsonl'
        rows = [json.loads(line) for line in history.read_text().splitlines()]
        rows[0]['targets'][0][2] = 1.1
        history.write_text(''.join(json.dumps(row)+'\n' for row in rows))
        self.manifest['segments'][0]['history']['sha256'] = phase2.sha(history)
        self.write_manifest()
        with self.assertRaisesRegex(ValueError, 'checkpoint boundary'):
            audit.audit(self.manifest_path, self.inspector)

    def test_rejects_reused_path_and_wrong_inspector(self):
        self.manifest['segments'][1]['checkpoint'] = self.manifest['segments'][0]['checkpoint']
        self.write_manifest()
        with self.assertRaises(ValueError):
            audit.audit(self.manifest_path, self.inspector)
        self.inspector.write_text(self.inspector.read_text()+'\n')
        with self.assertRaisesRegex(ValueError, 'inspector differs'):
            audit.audit(self.manifest_path, self.inspector)

    def test_frame_boundaries_and_cadence(self):
        with self.assertRaisesRegex(ValueError, 'structural frames'):
            audit.audit(self.manifest_path, self.inspector, require_frames=True)
        self.manifest['frame_interval_steps'] = 2
        for index, (start, end) in enumerate(((0, 2), (2, 4)), 1):
            path = self.root/f'frames-{index}.jsonl'
            rows = [{'step': step, 'time_ps': step/1000., 'temperature_k': 300.,
                     'positions_nm': [[step/100., 0., 0.], [1., 0., 0.]],
                     'velocities_nm_ps': [[0., 0., 0.], [0., 0., 0.]], 'box_nm': [3., 3., 3.]}
                    for step in (start, end)]
            path.write_text(''.join(json.dumps(row)+'\n' for row in rows))
            self.manifest['segments'][index-1]['frames'] = {'path': path.name, 'sha256': phase2.sha(path)}
        self.write_manifest()
        result = audit.audit(self.manifest_path, self.inspector, require_frames=True)
        self.assertTrue(result['structural_frame_boundaries_checked'])
        path = self.root/'frames-2.jsonl'
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        rows[0]['positions_nm'][0][0] += .01
        path.write_text(''.join(json.dumps(row)+'\n' for row in rows))
        self.manifest['segments'][1]['frames']['sha256'] = phase2.sha(path)
        self.write_manifest()
        with self.assertRaisesRegex(ValueError, 'segment boundary'):
            audit.audit(self.manifest_path, self.inspector, require_frames=True)

    def test_rejects_hard_link_alias_of_an_existing_artifact(self):
        alias = self.root/'alias.json'
        os.link(self.root/'checkpoint-1.json', alias)
        self.manifest['segments'][1]['checkpoint'] = {'path': alias.name, 'sha256': phase2.sha(alias)}
        self.write_manifest()
        with self.assertRaisesRegex(ValueError, 'unique regular files'):
            audit.audit(self.manifest_path, self.inspector)

    def test_pressure_trial_schedule_and_decisions(self):
        with self.assertRaisesRegex(ValueError, 'pressure trials'):
            audit.audit(self.manifest_path, self.inspector, require_trials=True)
        self.manifest['pressure_interval_steps'] = 2
        for index, step in enumerate((2, 4), 1):
            path = self.root/f'trials-{index}.jsonl'
            record = {'step': step, 'accepted': index == 1, 'acceptance_uniform': .9,
                      'old_volume_nm3': 10., 'proposed_volume_nm3': 10.1,
                      'length_scale': [1., 1., 1.], 'energy_change_kj_mol': .1,
                      'cost': 0. if index == 1 else 1.}
            path.write_text(json.dumps(record)+'\n')
            self.manifest['segments'][index-1]['trials'] = {'path': path.name, 'sha256': phase2.sha(path)}
        self.write_manifest()
        result = audit.audit(self.manifest_path, self.inspector, require_trials=True)
        self.assertTrue(result['pressure_trial_records_checked'])
        self.assertEqual([s['pressure_trials']['accepted'] for s in result['segments']], [1, 0])
        path = self.root/'trials-2.jsonl'
        record = json.loads(path.read_text())
        record['accepted'] = True
        path.write_text(json.dumps(record)+'\n')
        self.manifest['segments'][1]['trials']['sha256'] = phase2.sha(path)
        self.write_manifest()
        with self.assertRaisesRegex(ValueError, 'Metropolis decision'):
            audit.audit(self.manifest_path, self.inspector, require_trials=True)


if __name__ == '__main__':
    unittest.main()
