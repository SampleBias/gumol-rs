"""Tests for the small-amplitude fitted RMSF diagnostic."""

import json
import tempfile
from pathlib import Path
import unittest

import numpy as np

import compare_rmsf_amplitudes as diagnostic


class RmsfAmplitudeTests(unittest.TestCase):
    def setUp(self):
        self.fixture = json.loads(diagnostic.FIXTURE.read_text())

    def test_frame_generation_preserves_common_reference_and_moves_one_atom(self):
        frames = diagnostic.make_frames(self.fixture, 0.01, 5)
        reference = np.asarray(self.fixture["reference"])
        np.testing.assert_array_equal(frames[0], reference)
        relative = frames[1] - reference - self.fixture["translation_on_odd_frames"]
        np.testing.assert_allclose(relative[:5], 0, atol=1e-14)
        np.testing.assert_allclose(relative[5], [0, 0, 0.01], atol=1e-14)
        np.testing.assert_allclose(frames[2, 5] - reference[5], [0, 0, -0.01], atol=1e-14)

    def test_stable_reference_rejects_degenerate_fit_and_detects_motion(self):
        reference = np.asarray(self.fixture["reference"])
        rigid = diagnostic.make_frames(self.fixture, 0, 5)
        moving = diagnostic.make_frames(self.fixture, 0.01, 5)
        rigid_values, _ = diagnostic.stable_rmsf(rigid, reference)
        moving_values, _ = diagnostic.stable_rmsf(moving, reference)
        self.assertLess(np.max(rigid_values), 1e-12)
        self.assertGreater(np.max(moving_values), 1e-3)
        with self.assertRaisesRegex(ValueError, "degenerate"):
            diagnostic.stable_rmsf(np.zeros((2, 6, 3)), np.zeros((6, 3)))

    def test_comparison_distinguishes_nonfinite_and_reference_floor(self):
        result = diagnostic.compare_values([0, float("nan"), 1.1, 1, 1, 1], [1e-13, 1, 1, 1, 1, 1])
        self.assertEqual(result["nonfinite_atoms_zero_based"], [1])
        self.assertEqual(result["atoms_over_one_percent_zero_based"], [2])
        self.assertIsNone(result["relative_errors"][0])
        self.assertIsNone(result["values_angstrom"][1])

    def test_rows_validate_atom_order_and_preserve_nan(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "rows"
            path.write_text("\n".join(f"{i} {'nan' if i == 2 else '0.001'}" for i in range(1, 7)))
            result = diagnostic.parse_rows(path)
            self.assertTrue(np.isnan(result[1]))
            self.assertAlmostEqual(result[0], 0.01)
            path.write_text(path.read_text().replace("3 0.001", "4 0.001"))
            with self.assertRaisesRegex(ValueError, "order"):
                diagnostic.parse_rows(path)


if __name__ == "__main__":
    unittest.main()
