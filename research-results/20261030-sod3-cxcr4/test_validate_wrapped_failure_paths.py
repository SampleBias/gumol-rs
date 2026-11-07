"""Tests for wrapped-trajectory failure diagnostic helpers."""

from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np

import validate_wrapped_failure_paths as diagnostic


def trr_frame(step):
    header = struct.pack(">3i", 1993, 13, 12) + b"GMX_trn_file"
    header += struct.pack(">13i", 0, 0, 36, 0, 0, 0, 0, 72, 72, 0, 6, step, 0)
    header += struct.pack(">2f", step * .0001, 0.0)
    box = struct.pack(">9f", 3, 0, 0, 0, 3, 0, 0, 0, 3)
    positions = struct.pack(">18f", *[i / 10 for i in range(18)])
    velocities = struct.pack(">18f", *([0] * 18))
    return header + box + positions + velocities


class WrappedFailureHelpersTests(unittest.TestCase):
    def test_trr_decoder_checks_layout_steps_and_finiteness(self):
        data = b"".join(trr_frame(step) for step in range(1, 21))
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "segment.trr"
            path.write_bytes(data)
            steps, times, frames = diagnostic.read_recorded_trr(path)
            np.testing.assert_array_equal(steps, np.arange(1, 21))
            self.assertEqual(frames.shape, (20, 6, 3))
            self.assertAlmostEqual(times[-1], .002)
            self.assertAlmostEqual(frames[0, 1, 0], 3.0, places=6)
            malformed = bytearray(data)
            malformed[0] ^= 1
            wrong_step = bytearray(data)
            struct.pack_into(">i", wrong_step, 68, 2)
            not_finite = bytearray(data)
            struct.pack_into(">f", not_finite, 120, float("nan"))
            for broken in (bytes(malformed), bytes(wrong_step), bytes(not_finite), data[:-1], data + b"x"):
                path.write_bytes(broken)
                with self.assertRaises(ValueError):
                    diagnostic.read_recorded_trr(path)

    def test_bound_selection_preserves_early_frames_and_has_a_margin(self):
        distances = np.linspace(.9, 1.1, 20)
        bound, step, margin = diagnostic.choose_later_bound(distances)
        self.assertGreater(step, 11)
        self.assertGreater(margin, 1e-6)
        self.assertTrue(np.all(distances[:11] < bound))
        self.assertEqual(np.flatnonzero(distances >= bound)[0] + 1, step)
        self.assertEqual(struct.unpack(">d", bytes.fromhex(diagnostic.binary64_bits(bound)))[0], bound)
        for invalid in (np.ones(20), np.asarray([float("nan")] * 20), np.ones(19)):
            with self.assertRaises(ValueError):
                diagnostic.choose_later_bound(invalid)
        for invalid in (0.0, 15.0, float("nan")):
            with self.assertRaises(ValueError):
                diagnostic.binary64_bits(invalid)

    def test_partial_report_rejects_completed_or_malformed_output(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "analysis.txt.tmp"
            self.assertIsNone(diagnostic.partial_steps(path))
            text = "# step time_ps a b c d e f\n1 0.0001 0 0 0 0 0 0\n2 0.0002 0 0 0 0 0 0\n"
            path.write_text(text)
            self.assertEqual(diagnostic.partial_steps(path), [1, 2])
            for broken in (text + "# gumol analysis end\n", text.replace("1 0.0001 0 0 0 0 0 0", "1 0.0001"), text + "# step time_ps a b c d e f\n"):
                path.write_text(broken)
                with self.assertRaises(ValueError):
                    diagnostic.partial_steps(path)

    def test_ambiguity_fixture_has_explicit_low_temperature_and_policy(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            policy = diagnostic.fixture_inputs(directory, "link")
            self.assertEqual((directory / "run.toml").read_text().count("1e-24 K"), 2)
            self.assertEqual(policy["links"][0]["max_distance_angstrom_bits"], diagnostic.binary64_bits(14.9))
            diagnostic.fixture_inputs(directory, "bond")
            self.assertIn(f"{15.0:16.8E}", (directory / "fixture.prmtop").read_text())
            with self.assertRaises(ValueError):
                diagnostic.fixture_inputs(directory, "unknown")


if __name__ == "__main__":
    unittest.main()
