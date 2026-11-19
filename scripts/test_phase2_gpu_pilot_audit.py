import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import phase2_gpu_pilot_audit as audit


class GpuPilotAuditTests(unittest.TestCase):
    def test_backend_limits_and_nonfinite_values(self):
        case = {'step': 0, 'gpu_forces_kj_mol_nm': [[1.0, 0.0, 0.0]],
                'cpu_forces_kj_mol_nm': [[1.0, 0.0, 0.0]],
                'shared_energy_kj_mol': 5.0}
        audit.compare_backends(case, 1, 0)
        case['gpu_forces_kj_mol_nm'][0][0] = 1.1
        with self.assertRaises(ValueError):
            audit.compare_backends(case, 1, 0)
        case['gpu_forces_kj_mol_nm'][0][0] = float('nan')
        with self.assertRaises(ValueError):
            audit.compare_backends(case, 1, 0)

    def test_device_activity_must_increase_during_each_segment(self):
        def snapshot(n):
            return {'pair': [n, 0, 0], 'coulomb': [n, 0, 0]}
        values = [snapshot(n) for n in (1, 2, 3, 5, 6)]
        audit.check_counters(values)
        values[-1] = snapshot(5)
        with self.assertRaises(ValueError):
            audit.check_counters(values)
        values[-1] = {'pair': [6, 1, 0], 'coulomb': [6, 0, 0]}
        with self.assertRaises(ValueError):
            audit.check_counters(values)

    def test_counter_history_checks_each_completed_step(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'counters.jsonl'
            records = [{'step': n, 'pair': [n + 1, 0, 0], 'coulomb': [n + 1, 0, 0]}
                       for n in range(3)]
            path.write_text(''.join(json.dumps(row) + '\n' for row in records))
            first, last = audit.check_counter_history(path, 0, 2)
            self.assertEqual((first['step'], last['step']), (0, 2))
            records[-1]['pair'] = records[-2]['pair']
            path.write_text(''.join(json.dumps(row) + '\n' for row in records))
            with self.assertRaises(ValueError):
                audit.check_counter_history(path, 0, 2)
            records[-1]['pair'] = [3, 1, 0]
            path.write_text(''.join(json.dumps(row) + '\n' for row in records))
            with self.assertRaises(ValueError):
                audit.check_counter_history(path, 0, 2)
    def test_replay_rejects_missing_or_changed_state(self):
        state = {'step': 501, 'positions_nm': [[1.0, 2.0, 3.0]],
                 'velocities_nm_ps': [[0.0, 0.0, 0.0]], 'box_nm': [5.0, 5.0, 5.0]}
        audit.compare_replay([state], [state.copy()], 1, 501, 1)
        with self.assertRaises(ValueError):
            audit.compare_replay([state], [], 1, 501, 1)
        altered = {**state, 'box_nm': [5.1, 5.0, 5.0]}
        with self.assertRaises(ValueError):
            audit.compare_replay([state], [altered], 1, 501, 1)

    def test_checkpoint_requires_hash_step_and_random_state(self):
        payload = json.dumps({
            'phase': json.dumps({'phase': {'step': '508'}}),
            'thermostat': {'algorithm': 'rand_xorshift-0.3.0', 'state': {'x': 1}},
            'barostat': {'algorithm': 'rand_xorshift-0.3.0', 'rng': {'x': 2}, 'steps': '508'},
        })
        envelope = {'version': 1, 'component': 'experimental-molecular-npt',
                    'payload': payload, 'sha256': hashlib.sha256(payload.encode()).hexdigest()}
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / 'checkpoint.json'
            path.write_text(json.dumps(envelope))
            record = {'path': path.name, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
            self.assertEqual(audit.verify_file(root, record, path.name), path)
            state = audit.checkpoint(path, 508)
            self.assertEqual(state[1]['steps'], '508')
            with self.assertRaises(ValueError):
                audit.checkpoint(path, 509)
            envelope['payload'] += ' '
            path.write_text(json.dumps(envelope))
            with self.assertRaises(ValueError):
                audit.checkpoint(path, 508)
            with self.assertRaises(ValueError):
                audit.verify_file(root, record, path.name)


if __name__ == '__main__':
    unittest.main()
