"""Checks for filesystem error injection and artifact classification."""

import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

import validate_wrapped_io_failures as diagnostic


@unittest.skipUnless(sys.platform.startswith("linux"), "filesystem fault probe requires Linux")
class WrappedIoFailureTests(unittest.TestCase):
    def test_missing_prepared_failed_and_completed_records_are_distinct(self):
        baseline = b"# report\n# gumol analysis end\n"
        digest = hashlib.sha256(baseline).hexdigest()
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            record, pending = directory / "record.json", directory / "record.json.tmp"
            report, report_tmp = directory / "analysis.txt", directory / "analysis.txt.tmp"
            self.assertEqual(diagnostic.inspect_failure("prepared-write", directory, baseline)["authoritative_record_state"], "missing")
            pending.write_text(json.dumps({"state": "prepared"}))
            self.assertEqual(diagnostic.inspect_failure("prepared-sync", directory, baseline)["temporary_record_state"], "prepared")
            pending.unlink()
            record.write_text(json.dumps({"kind": "offline-analysis", "state": "failed", "failure": "I/O error", "report": None}))
            report_tmp.write_bytes(baseline)
            detail = diagnostic.inspect_failure("report-sync", directory, baseline)
            self.assertTrue(detail["temporary_report_has_finalization_marker"])
            report_tmp.unlink()
            report.write_bytes(baseline)
            self.assertEqual(diagnostic.inspect_failure("report-dir-sync", directory, baseline)["authoritative_record_state"], "failed")
            record.write_text(json.dumps({"kind": "offline-analysis", "state": "prepared"}))
            pending.write_text(json.dumps({"state": "completed"}))
            detail = diagnostic.inspect_failure("completed-rename", directory, baseline)
            self.assertEqual(detail["authoritative_record_state"], "prepared")
            self.assertEqual(detail["temporary_record_state"], "completed")
            pending.unlink()
            record.write_text(json.dumps({"kind": "offline-analysis", "state": "completed", "report": {"sha256": digest}}))
            self.assertEqual(diagnostic.inspect_failure("completed-dir-sync", directory, baseline)["authoritative_record_state"], "completed")

    def test_inspector_rejects_false_completion_or_unexpected_publication(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            record = directory / "record.json"
            record.write_text(json.dumps({"kind": "offline-analysis", "state": "failed", "failure": "I/O", "report": {"sha256": "incorrect"}}))
            with self.assertRaisesRegex(ValueError, "failed record"):
                diagnostic.inspect_failure("report-write", directory, b"baseline")
            record.write_text(json.dumps({"kind": "offline-analysis", "state": "failed", "failure": "I/O", "report": None}))
            (directory / "analysis.txt").write_bytes(b"baseline")
            with self.assertRaisesRegex(ValueError, "published report"):
                diagnostic.inspect_failure("report-link", directory, b"baseline")
            with self.assertRaisesRegex(ValueError, "unknown"):
                diagnostic.inspect_failure("unknown", directory, b"baseline")

    def test_inject_requires_exact_marker_and_structured_error(self):
        script = ("import json,os,sys; os.write(int(os.environ['GUMOL_IO_FAILURE_NOTIFY_FD']), b'A'); "
                  "print(json.dumps({'status':'error','message':'No space left on device'})); sys.exit(3)")
        with tempfile.TemporaryDirectory() as temporary:
            result = diagnostic.inject([sys.executable, "-c", script], "prepared-write", Path(temporary), Path("/dev/null"), dict(os.environ), timeout=5)
            self.assertEqual(result["injected_errno"], "ENOSPC")
            self.assertTrue(result["original_error_visible_in_json"])
            wrong = script.replace("b'A'", "b'X'")
            with self.assertRaisesRegex(ValueError, "exactly once"):
                diagnostic.inject([sys.executable, "-c", wrong], "prepared-write", Path(temporary), Path("/dev/null"), dict(os.environ), timeout=5)


if __name__ == "__main__":
    unittest.main()
