"""Checks for calibration and simultaneous image-jump diagnostics."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

import validate_multiaxis_wrapped_jumps as diagnostic


class MultiaxisJumpTests(unittest.TestCase):
    def setUp(self):
        self.fixture = json.loads(diagnostic.FIXTURE.read_text())
        self.positions = np.asarray(self.fixture["coordinates"], dtype=float)
        self.steps = np.arange(1, 21)

    def frames(self, *, delay_z=False):
        frames = np.tile(self.positions, (20, 1, 1))
        for frame in range(20):
            for target in self.fixture["targets"]:
                component, axis = target["component"], target["axis"]
                offset = 0.00105 - (frame + (0 if delay_z and axis == 2 else 1)) * 0.0001
                frames[frame, component * 2:component * 2 + 2, axis] += offset
        return frames

    def test_calibration_shifts_entire_components_without_mutating_input(self):
        frames = np.tile(self.positions, (20, 1, 1))
        for frame in range(20):
            for target in self.fixture["targets"]:
                component, axis = target["component"], target["axis"]
                frames[frame, component * 2:component * 2 + 2, axis] -= 0.0001 * (frame + 1)
        before = self.positions.copy()
        adjusted, shifts = diagnostic.calibrate(self.positions, frames, self.steps, self.fixture)
        np.testing.assert_array_equal(self.positions, before)
        self.assertEqual(len(shifts), 3)
        for target, item in zip(self.fixture["targets"], shifts):
            self.assertAlmostEqual(item["component_shift_angstrom"], 0.00105, places=10)
            a, b, axis = target["component"] * 2, target["component"] * 2 + 1, target["axis"]
            self.assertAlmostEqual(adjusted[a, axis] - before[a, axis], adjusted[b, axis] - before[b, axis], places=12)
        with self.assertRaisesRegex(ValueError, "motion"):
            diagnostic.calibrate(self.positions, np.tile(self.positions, (20, 1, 1)), self.steps, self.fixture)
        frames[10, 0, 0] = float("nan")
        with self.assertRaisesRegex(ValueError, "calibration frames"):
            diagnostic.calibrate(self.positions, frames, self.steps, self.fixture)

    def test_simultaneous_crossings_include_root_and_two_other_axes(self):
        frames = self.frames()
        wrapped = (frames + 15.0) % 30.0 - 15.0
        result = diagnostic.compare_jumps(frames, wrapped, self.steps, self.fixture)
        self.assertEqual(result["status"], "passed")
        self.assertEqual([(x["representative"], x["axis"]) for x in result["target_events"]], [(0, 0), (2, 1), (4, 2)])
        self.assertTrue(all(x["events"][0]["before_step"] == 10 for x in result["target_events"]))
        self.assertGreater(abs(result["reconstructed_root_x_jump_angstrom"]), 29)
        self.assertLess(result["maximum_reconstructed_root_relative_error_angstrom"], 1e-10)

    def test_mistimed_crossing_is_partial_and_corruption_fails(self):
        frames = self.frames(delay_z=True)
        wrapped = (frames + 15.0) % 30.0 - 15.0
        result = diagnostic.compare_jumps(frames, wrapped, self.steps, self.fixture)
        self.assertEqual(result["status"], "partial")
        self.assertEqual(result["target_events"][2]["status"], "partial")
        self.assertEqual(result["target_events"][2]["events"][0]["before_step"], 11)
        wrapped[0, 1, 2] += 0.01
        with self.assertRaisesRegex(ValueError, "centered images"):
            diagnostic.compare_jumps(frames, wrapped, self.steps, self.fixture)
        with self.assertRaisesRegex(ValueError, "validation frames"):
            diagnostic.compare_jumps(frames, wrapped, np.arange(20), self.fixture)

    def test_input_writer_preserves_all_six_positions(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            diagnostic.write_coordinates(directory, self.positions)
            lines = (directory / "fixture.inpcrd").read_text().splitlines()
            data = [float(value) for line in lines[2:4] for value in line.split()]
            np.testing.assert_array_equal(np.asarray(data).reshape(6, 3), self.positions)
            with self.assertRaises(ValueError):
                diagnostic.write_coordinates(directory, self.positions[:5])


if __name__ == "__main__":
    unittest.main()
