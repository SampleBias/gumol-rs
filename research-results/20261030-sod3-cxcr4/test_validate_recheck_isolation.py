"""Checks for the residual-race probe's live boundary handshake."""

import os
from pathlib import Path
import sys
import tempfile
import unittest

import validate_recheck_isolation as diagnostic


@unittest.skipUnless(sys.platform.startswith("linux"), "mutation probe requires Linux")
class RecheckIsolationTests(unittest.TestCase):
    def test_post_check_mutation_occurs_before_response(self):
        script = (
            "import json,os,sys; "
            "os.write(int(os.environ['GUMOL_MUTATION_NOTIFY_FD']),b'S'); "
            "assert os.read(int(os.environ['GUMOL_MUTATION_RESUME_FD']),1)==b'R'; "
            "assert open(sys.argv[1],'rb').read()==b'dat`'; "
            "print(json.dumps({'status':'ok'}))"
        )
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            target = directory / "trajectory.trr"
            target.write_bytes(b"data")
            result, before, changed = diagnostic.paused_mutation(
                [sys.executable, "-c", script, str(target)], "verify-before-stdout", directory,
                target, "trajectory", Path("/dev/null"), dict(os.environ), timeout=5)
            self.assertEqual((before, changed), (b"data", b"dat`"))
            self.assertEqual(result["marker"], "S")
            self.assertEqual(result["exit_code"], 0)

    def test_both_late_boundaries_cover_source_and_local_files(self):
        expected = {"source-record", "capture", "source-trr", "selection", "policy", "trajectory"}
        self.assertEqual(set(diagnostic.CASES["analysis-before-completed-rename"]), expected)
        self.assertEqual(set(diagnostic.CASES["verify-before-stdout"]), expected)


if __name__ == "__main__":
    unittest.main()
