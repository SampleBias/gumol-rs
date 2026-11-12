"""Checks for status reads while a history file is being written."""
from pathlib import Path
import tempfile
import unittest

from phase2_matched_water_status import last_step


class MatchedWaterStatusTests(unittest.TestCase):
    def test_missing_and_partial_records_do_not_claim_progress(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'history.jsonl'
            self.assertIsNone(last_step(path))
            path.write_text('{"kind":"constraint-history"}\n{"kind":"step","step":7}\n{"kind":"step"')
            self.assertEqual(last_step(path), 7)

    def test_finished_history_reports_final_step(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'history.jsonl'
            path.write_text('{"kind":"step","step":7}\n{"kind":"end","final_step":8}\n')
            self.assertEqual(last_step(path), 8)


if __name__ == '__main__':
    unittest.main()
