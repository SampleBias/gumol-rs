"""Tests for deterministic concurrent-modification probe controls."""

import os
from pathlib import Path
import sys
import tempfile
import unittest

import validate_concurrent_modification as diagnostic


@unittest.skipUnless(sys.platform.startswith("linux"), "mutation probe requires Linux")
class ConcurrentModificationTests(unittest.TestCase):
    def test_mutation_preserves_size_and_json_trailing_whitespace(self):
        self.assertEqual(diagnostic.mutation(b'{"a":1}\n', "source-record"), b'{"a":1} ')
        self.assertEqual(diagnostic.mutation(b"data", "trajectory"), b"dat`")
        with self.assertRaisesRegex(ValueError, "empty"):
            diagnostic.mutation(b"", "trajectory")
        with self.assertRaisesRegex(ValueError, "trailing newline"):
            diagnostic.mutation(b"{}", "record")

    def test_live_boundary_mutation_happens_before_resume(self):
        script = (
            "import json,os,sys; "
            "os.write(int(os.environ['GUMOL_MUTATION_NOTIFY_FD']),b'V'); "
            "assert os.read(int(os.environ['GUMOL_MUTATION_RESUME_FD']),1)==b'R'; "
            "assert open(sys.argv[1],'rb').read()==b'dat`'; "
            "print(json.dumps({'status':'error','message':'controlled'})); sys.exit(3)"
        )
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            target = directory / "trajectory.trr"
            target.write_bytes(b"data")
            result, before, after = diagnostic.paused_mutation(
                [sys.executable, "-c", script, str(target)], "verify-before-report-open", directory,
                target, "trajectory", Path("/dev/null"), dict(os.environ), timeout=5)
            self.assertEqual((before, after, target.read_bytes()), (b"data", b"dat`", b"dat`"))
            self.assertEqual(result["marker"], "V")
            self.assertEqual(result["exit_code"], 3)

    def test_unknown_stage_or_target_rejected(self):
        with self.assertRaisesRegex(ValueError, "unknown"):
            diagnostic.paused_mutation([], "verify-before-report-open", Path("/tmp"), Path("/tmp/x"), "not-a-target", Path("/dev/null"), {})


if __name__ == "__main__":
    unittest.main()
