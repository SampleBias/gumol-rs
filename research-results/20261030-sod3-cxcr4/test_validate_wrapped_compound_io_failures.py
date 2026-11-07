"""Checks for compound filesystem fault evidence and artifact classification."""

import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

import validate_wrapped_compound_io_failures as diagnostic


@unittest.skipUnless(sys.platform.startswith("linux"), "filesystem fault probe requires Linux")
class CompoundIoFailureTests(unittest.TestCase):
    def test_markers_must_prove_order_and_repeated_persistent_failure(self):
        template = ("import json,os,sys; os.write(int(os.environ['GUMOL_COMPOUND_NOTIFY_FD']), MARKERS); "
                    "print(json.dumps({'status':'error','message':'No space left on device; Input/output error'})); sys.exit(3)")
        with tempfile.TemporaryDirectory() as temporary:
            def run(markers):
                code = template.replace("MARKERS", repr(markers))
                return diagnostic.inject([sys.executable, "-c", code], "persistent-report-failed-write", Path(temporary), Path("/dev/null"), dict(os.environ), timeout=5)
            result = run(b"PPQ")
            self.assertEqual(result["primary_injections"], 2)
            self.assertTrue(result["primary_visible_in_json"] and result["secondary_visible_in_json"])
            for markers in (b"PQ", b"PQP", b"PPQQ", b"QQ"):
                with self.assertRaisesRegex(ValueError, "order or persistence"):
                    run(markers)

    def test_only_published_record_is_authoritative(self):
        baseline = b"report\n# gumol analysis end\n"
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            record, pending = directory / "record.json", directory / "record.json.tmp"
            (directory / "analysis.txt.tmp").write_bytes(baseline)
            record.write_text(json.dumps({"kind": "offline-analysis", "state": "prepared"}))
            pending.write_text(json.dumps({"state": "failed", "failure": "Permission denied"}))
            result = diagnostic.inspect_failure("link-failed-sync", directory, baseline)
            self.assertEqual(result["authoritative_record_state"], "prepared")
            self.assertEqual(result["temporary_record_state"], "failed")
            record.write_text(json.dumps({"kind": "offline-analysis", "state": "failed", "failure": "Permission denied", "report": None}))
            self.assertEqual(diagnostic.inspect_failure("link-failed-dir-sync", directory, baseline)["authoritative_record_state"], "failed")
            (directory / "analysis.txt").write_bytes(baseline)
            with self.assertRaisesRegex(ValueError, "unexpected published"):
                diagnostic.inspect_failure("link-failed-dir-sync", directory, baseline)


if __name__ == "__main__":
    unittest.main()
