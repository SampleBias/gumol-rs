"""Checks for frame-count and representation RMSF diagnostic helpers."""

from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np

import diagnose_gromacs_rmsf_precision as diagnostic


class RmsfPrecisionTests(unittest.TestCase):
    def test_g96_roundtrip_checks_positions_and_timestamps(self):
        positions = np.asarray([[0.0, 1.2, 2.3], [10.0001, 4.5, 6.7]])
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "frames.g96"
            text = diagnostic.g96_frame(positions, 0) + diagnostic.g96_frame(positions + 0.0001, 1)
            path.write_text(text)
            decoded = diagnostic.read_g96(path, 2, 2)
            np.testing.assert_allclose(decoded, [positions, positions + 0.0001], atol=1e-8, rtol=0)
            path.write_text(text.replace("1.000000", "2.000000", 1))
            with self.assertRaises(ValueError):
                diagnostic.read_g96(path, 2, 2)

    def test_trr_header_checks_actual_position_precision(self):
        header = struct.pack(">3i", 1993, 13, 12) + b"GMX_trn_file" + struct.pack(">13i", 0, 0, 72, 0, 0, 0, 0, 144, 0, 0, 6, 0, 0) + b"\0" * 8
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "fixture.trr"
            path.write_bytes(header)
            self.assertEqual(diagnostic.trr_precision(path, 6)["real_bytes"], 8)
            path.write_bytes(header[:3] + b"\0" + header[4:])
            with self.assertRaisesRegex(ValueError, "header"):
                diagnostic.trr_precision(path, 6)
            broken = struct.pack(">3i", 1993, 13, 12) + b"GMX_trn_file" + struct.pack(">13i", 0, 0, 72, 0, 0, 0, 0, 72, 0, 0, 6, 0, 0) + b"\0" * 8
            path.write_bytes(broken)
            with self.assertRaisesRegex(ValueError, "precision"):
                diagnostic.trr_precision(path, 6)

    def test_numpy_reference_removes_rigid_translation(self):
        base = np.asarray([[20.5, 1, 1], [21.1, 1.3, 1.2], [8.5, 1.4, 1.5], [9.1, 1.6, 1.7], [16.5, 1.1, 1.3], [17.1, 1.4, 1.7]])
        reference = base.copy()
        reference[:2, 0] -= 20.0
        reference[4:, 0] -= 20.0
        frames = np.asarray([base, base + [0.1, 0.1, 0], base])
        self.assertLess(float(np.max(diagnostic.fitted_rmsf(frames, reference))), 1e-12)
        frames[1, 5, 2] += 0.1
        self.assertGreater(float(np.max(diagnostic.fitted_rmsf(frames, reference))), 1e-3)

    def test_count_and_partial_status_checks_fail_closed(self):
        diagnostic.check_frame_count("# Atoms  6\nCoords  20  1.0\n", 20)
        with self.assertRaises(ValueError):
            diagnostic.check_frame_count("# Atoms  6\nCoords  19  1.0\n", 20)
        finite = {"status": "finite", "comparison": {"within_limit": True}}
        nofit = {"status": "finite", "comparison": None}
        self.assertFalse(diagnostic.diagnostic_is_partial([{"measures": {"fit": finite, "nofit": nofit}}]))
        self.assertTrue(diagnostic.diagnostic_is_partial([{"measures": {"fit": {"status": "nonfinite"}, "nofit": nofit}}]))
        self.assertTrue(diagnostic.diagnostic_is_partial([{"measures": {"fit": {"status": "finite", "comparison": {"within_limit": False}}, "nofit": nofit}}]))


if __name__ == "__main__":
    unittest.main()
