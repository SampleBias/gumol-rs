"""Checks for whole-component simultaneous crossing diagnostics."""

import json
import unittest

import numpy as np

import validate_simultaneous_components as diagnostic


class SimultaneousComponentTests(unittest.TestCase):
    def setUp(self):
        self.fixture = json.loads(diagnostic.FIXTURE.read_text())
        self.positions = np.asarray(self.fixture["coordinates"], dtype=float)
        self.steps = np.arange(1, 21)

    def frames(self):
        frames = np.tile(self.positions, (20, 1, 1))
        for frame in range(20):
            offset = .00105 - (frame + 1) * .0001
            for target in self.fixture["targets"]:
                component, axis = target["component"], target["axis"]
                frames[frame, component * 2:component * 2 + 2, axis] += offset
        return frames

    def test_partner_calibration_preserves_input_and_records_directions(self):
        frames = np.tile(self.positions, (20, 1, 1))
        for frame in range(20):
            for target in self.fixture["targets"]:
                partner, axis = target["component"] * 2 + 1, target["axis"]
                frames[frame, partner, axis] += .0001 * (frame + 1)
        before = self.positions.copy()
        adjusted, shifts = diagnostic.calibrate_partners(self.positions, self.fixture, self.steps, frames)
        np.testing.assert_array_equal(self.positions, before)
        self.assertEqual([item["atom"] for item in shifts], [1, 3, 5])
        for target, item in zip(self.fixture["targets"], shifts):
            partner, axis = item["atom"], item["axis"]
            self.assertAlmostEqual(item["atom_shift_angstrom"], -.00105, places=10)
            self.assertAlmostEqual(adjusted[partner, axis] - before[partner, axis], -.00105, places=10)
            self.assertEqual(adjusted[target["representative"], axis], before[target["representative"], axis])
        with self.assertRaisesRegex(ValueError, "motion"):
            diagnostic.calibrate_partners(self.positions, self.fixture, self.steps, np.tile(self.positions, (20, 1, 1)))
        frames[10, 1, 0] = float("nan")
        with self.assertRaisesRegex(ValueError, "calibration frames"):
            diagnostic.calibrate_partners(self.positions, self.fixture, self.steps, frames)

    def test_both_atoms_and_centers_cross_in_same_interval(self):
        frames = self.frames()
        wrapped = (frames + 15.0) % 30.0 - 15.0
        result = diagnostic.check_components(frames, wrapped, self.steps, self.fixture)
        self.assertEqual(result["status"], "passed")
        self.assertEqual(len(result["detected_image_jumps"]), 6)
        self.assertTrue(all(component["center_crossed"] for component in result["components"]))
        self.assertTrue(all(atom["status"] == "passed" for component in result["components"] for atom in component["atoms"]))

    def test_atom_jumps_do_not_prove_component_center_crossing(self):
        frames = self.frames()
        # Equal and opposite mass-weighted displacements keep the first
        # component's center on the plane while both atoms change images.
        for frame in range(20):
            offset = .00105 - (frame + 1) * .0001
            frames[frame, 0, 0] = 15.0 + offset
            frames[frame, 1, 0] = 15.0 - offset * 12.0 / 14.0
        wrapped = (frames + 15.0) % 30.0 - 15.0
        result = diagnostic.check_components(frames, wrapped, self.steps, self.fixture)
        self.assertEqual(result["status"], "partial")
        self.assertFalse(result["components"][0]["center_crossed"])
        self.assertTrue(all(atom["status"] == "passed" for atom in result["components"][0]["atoms"]))

    def test_mistimed_partner_and_corrupted_images_fail_closed(self):
        frames = self.frames()
        for frame in range(20):
            frames[frame, 5, 2] = 15.0 + .00105 - frame * .0001
        wrapped = (frames + 15.0) % 30.0 - 15.0
        result = diagnostic.check_components(frames, wrapped, self.steps, self.fixture)
        self.assertEqual(result["status"], "partial")
        self.assertEqual(result["components"][2]["atoms"][1]["status"], "partial")
        wrapped[0, 1, 1] += .01
        with self.assertRaisesRegex(ValueError, "centered images"):
            diagnostic.check_components(frames, wrapped, self.steps, self.fixture)


if __name__ == "__main__":
    unittest.main()
