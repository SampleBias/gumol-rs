"""Failure-oriented checks of the Phase 2 per-step evidence reader."""
import copy
import json
import tempfile
import unittest
from pathlib import Path

import phase2


class ConstraintHistoryTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.path = Path(self.directory.name) / 'history.jsonl'
        self.rows = [
            {'schema_version': 1, 'kind': 'constraint-history', 'initial_step': 42,
             'atoms': 3, 'constraint_count': 3, 'relative_tolerance': 1e-4,
             'distance_unit': 'angstrom', 'initial_maximum_relative_error': 0.,
             'targets': [[0, 1, 1.], [0, 2, 1.], [1, 2, 2**.5]]},
            {'kind': 'step', 'step': 43, 'constraint_count': 3, 'maximum_relative_error': 1e-5},
            {'kind': 'step', 'step': 44, 'constraint_count': 3, 'maximum_relative_error': 2e-5},
            {'kind': 'end', 'final_step': 44, 'completed_steps': 2},
        ]

    def write(self, rows):
        self.path.write_text(''.join(json.dumps(row) + '\n' for row in rows))

    def test_complete_history_and_explicit_requested_length(self):
        self.write(self.rows)
        result = phase2.verify_history(self.path, 2)
        self.assertEqual(result['completed_steps'], 2)
        self.assertEqual(result['constraint_count'], 3)
        self.assertEqual(result['maximum_relative_error'], 2e-5)
        with self.assertRaises(ValueError):
            phase2.verify_history(self.path, 3)

    def test_corruption_missing_reordered_duplicate_and_nonfinite_samples(self):
        changes = [
            lambda rows: rows.pop(),
            lambda rows: rows.pop(1),
            lambda rows: rows.insert(2, rows[1]),
            lambda rows: rows[1].update(step=44),
            lambda rows: rows[1].update(constraint_count=2),
            lambda rows: rows[1].update(maximum_relative_error=1.01e-4),
            lambda rows: rows[1].update(maximum_relative_error=float('nan')),
            lambda rows: rows[1].update(maximum_relative_error=float('inf')),
            lambda rows: rows[1].update(maximum_relative_error=True),
            lambda rows: rows[1].update(step=True),
            lambda rows: rows[0].update(relative_tolerance=1e-3),
            lambda rows: rows[0].update(schema_version=True),
            lambda rows: rows[0]['targets'].pop(),
            lambda rows: rows[0]['targets'].__setitem__(2, rows[0]['targets'][0]),
            lambda rows: rows[0]['targets'][2].__setitem__(2, 0.),
            lambda rows: rows[0]['targets'][2].__setitem__(1, 3),
            lambda rows: rows[0].update(initial_maximum_relative_error=2e-4),
            lambda rows: rows[-1].update(completed_steps=1),
            lambda rows: rows[-1].update(final_step=43),
            lambda rows: rows.append(rows[-1]),
        ]
        for mutation in changes:
            with self.subTest(mutation=changes.index(mutation)):
                rows = copy.deepcopy(self.rows)
                mutation(rows)
                self.write(rows)
                with self.assertRaises(ValueError):
                    phase2.verify_history(self.path, 2)

    def test_duplicate_json_fields_and_truncated_tail(self):
        self.write(self.rows)
        text = self.path.read_text()
        for corrupted in (text.replace('"step": 43', '"step": 42, "step": 43'), text[:-4], text + '\n'):
            self.path.write_text(corrupted)
            with self.assertRaises(ValueError):
                phase2.verify_history(self.path, 2)


if __name__ == '__main__':
    unittest.main()
