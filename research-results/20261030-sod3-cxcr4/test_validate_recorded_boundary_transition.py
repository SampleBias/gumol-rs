"""Tests for detecting crossings in recorded unwrapped coordinates."""

import unittest

import numpy as np

import validate_recorded_boundary_transition as diagnostic


class BoundaryTransitionTests(unittest.TestCase):
    def test_crossing_reports_adjacent_steps_and_cell_indices(self):
        values = np.linspace(15.001, 14.999, 20)
        result = diagnostic.crossing(values, np.arange(1, 21))
        self.assertEqual((result["before_step"], result["after_step"]), (10, 11))
        self.assertEqual((result["centered_cell_index_before"], result["centered_cell_index_after"]), (1, 0))
        for bad, steps in ((np.full(20, 15.001), np.arange(1, 21)),
                           (values, np.arange(20)),
                           (np.asarray([float("nan")] * 20), np.arange(1, 21)),
                           (values[::-1], np.arange(1, 21))):
            with self.assertRaises(ValueError):
                diagnostic.crossing(bad, steps)

    def test_recorded_crossing_and_reimaged_reference_control(self):
        frame = np.asarray([[14.4, .1, .2], [-14.8, .7, .3], [-14.1, 1.2, .1], [-13.3, 1., .6], [15.0005, -1.1, .6], [-14.9995, -1.2, 1.2]])
        frames = np.tile(frame, (20, 1, 1))
        for step, x in enumerate(np.linspace(15.0005, 14.9995, 20)):
            frames[step, 4, 0] = x
            frames[step, 5, 0] = x - 30
        result = diagnostic.evaluate_crossing(frames, np.arange(1, 21))
        self.assertTrue(result["crossing_requirements_met"])
        self.assertLess(result["independent_reimaged_control_max_root_relative_error_angstrom"], 1e-10)
        self.assertLess(result["maximum_absolute_raw_coordinate_step_angstrom"], .01)

    def test_center_crossing_does_not_claim_representative_crossing(self):
        frame = np.asarray([[14.4, .1, .2], [-14.8, .7, .3], [-14.1, 1.2, .1], [-13.3, 1., .6], [15.0005, -1.1, .6], [-14.9995, -1.2, 1.2]])
        frames = np.tile(frame, (20, 1, 1))
        frames[:, 5, 0] = np.linspace(-14.9995, -15.003, 20)
        result = diagnostic.evaluate_crossing(frames, np.arange(1, 21))
        self.assertFalse(result["crossing_requirements_met"])
        self.assertIsNotNone(result["component_center_of_mass"])
        self.assertIsNone(result["representative_atom_4"])


if __name__ == "__main__":
    unittest.main()
