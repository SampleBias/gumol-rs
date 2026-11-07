"""Tests for inspection and controlled interruption helpers."""

import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

import validate_interrupted_wrapped_analysis as diagnostic


@unittest.skipUnless(sys.platform.startswith("linux"), "interruption probe requires Linux")
class InterruptedAnalysisTests(unittest.TestCase):
    def test_inspects_each_publication_boundary_without_adopting_temporary_record(self):
        baseline = b"# gumol analysis\n1 0.001 1.0\n# gumol analysis end\n"
        digest = hashlib.sha256(baseline).hexdigest()
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            record = directory / "record.json"
            record.write_text(json.dumps({"kind": "offline-analysis", "state": "prepared"}))
            detail = diagnostic.inspect_interrupted("after-prepared-rename", directory, baseline)
            self.assertEqual(detail["authoritative_record_state"], "prepared")
            report_tmp = directory / "analysis.txt.tmp"
            report_tmp.write_bytes(baseline[:12])
            detail = diagnostic.inspect_interrupted("during-report-write", directory, baseline)
            self.assertEqual(detail["temporary_report_prefix_bytes"], 12)
            report_tmp.write_bytes(baseline)
            report = directory / "analysis.txt"
            os.link(report_tmp, report)
            detail = diagnostic.inspect_interrupted("after-report-link", directory, baseline)
            self.assertTrue(detail["report_and_temporary_are_hard_links"])
            report_tmp.unlink()
            temporary_record = directory / "record.json.tmp"
            temporary_record.write_text(json.dumps({"state": "completed", "report": {"sha256": digest}}))
            detail = diagnostic.inspect_interrupted("before-completed-rename", directory, baseline)
            self.assertEqual(detail["authoritative_record_state"], "prepared")
            self.assertEqual(detail["temporary_record_state"], "completed")
            record.write_text(json.dumps({"kind": "offline-analysis", "state": "completed", "report": {"sha256": digest}}))
            temporary_record.unlink()
            detail = diagnostic.inspect_interrupted("after-completed-rename", directory, baseline)
            self.assertEqual(detail["authoritative_record_state"], "completed")

    def test_inspector_rejects_wrong_state_and_finalized_partial_report(self):
        baseline = b"# header\n# gumol analysis end\n"
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            (directory / "record.json").write_text(json.dumps({"kind": "offline-analysis", "state": "completed"}))
            with self.assertRaisesRegex(ValueError, "record state"):
                diagnostic.inspect_interrupted("after-prepared-rename", directory, baseline)
            (directory / "record.json").write_text(json.dumps({"kind": "offline-analysis", "state": "prepared"}))
            (directory / "analysis.txt.tmp").write_bytes(baseline)
            with self.assertRaisesRegex(ValueError, "unfinalized"):
                diagnostic.inspect_interrupted("during-report-write", directory, baseline)

    def test_snapshot_detects_byte_changes_and_rejects_symlinks(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            path = directory / "record.json"
            path.write_text("first")
            first = diagnostic.snapshot_tree(directory)
            path.write_text("other")
            self.assertNotEqual(first, diagnostic.snapshot_tree(directory))
            (directory / "link").symlink_to(path)
            with self.assertRaisesRegex(ValueError, "symlink"):
                diagnostic.snapshot_tree(directory)

    def test_interrupt_waits_for_marker_and_reaps_only_its_child(self):
        child = "import os,time; os.write(int(os.environ['GUMOL_INTERRUPT_NOTIFY_FD']), b'P'); time.sleep(30)"
        with tempfile.TemporaryDirectory() as temporary:
            result = diagnostic.interrupt([sys.executable, "-c", child], "after-prepared-rename", Path(temporary), Path("/dev/null"), dict(os.environ), timeout=5)
        self.assertEqual(result["signal"], "SIGKILL")
        self.assertEqual(result["returncode"], -9)
        self.assertEqual(result["stdout_bytes"], 0)
        with self.assertRaisesRegex(ValueError, "unknown"):
            diagnostic.interrupt([], "not-a-stage", Path("/tmp"), Path("/dev/null"), dict(os.environ))


if __name__ == "__main__":
    unittest.main()
