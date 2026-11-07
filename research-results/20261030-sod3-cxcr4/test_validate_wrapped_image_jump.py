"""Checks for the recorded wrapped-image jump oracle."""

import unittest

import numpy as np

import validate_wrapped_image_jump as diagnostic


class WrappedImageJumpTests(unittest.TestCase):
    def test_detects_true_jump_and_matches_centered_images(self):
        unwrapped = np.zeros((20, 6, 3))
        unwrapped[:, 4, 0] = np.linspace(15.001, 14.999, 20)
        wrapped = (unwrapped + 15.0) % 30.0 - 15.0
        result = diagnostic.check_image_jump(unwrapped, wrapped, np.arange(1, 21))
        self.assertEqual((result["before_step"], result["after_step"]), (10, 11))
        self.assertGreater(result["wrapped_jump_angstrom"], 29)
        self.assertLess(abs(result["unwrapped_displacement_angstrom"]), .1)

    def test_rejects_absent_or_wrongly_imaged_trajectory(self):
        unwrapped = np.zeros((20, 6, 3))
        wrapped = unwrapped.copy()
        with self.assertRaisesRegex(ValueError, "image jump"):
            diagnostic.check_image_jump(unwrapped, wrapped, np.arange(1, 21))
        unwrapped[:, 4, 0] = np.linspace(15.001, 14.999, 20)
        wrapped = (unwrapped + 15.0) % 30.0 - 15.0
        wrapped[3, 1, 0] += .01
        with self.assertRaisesRegex(ValueError, "independently wrapped"):
            diagnostic.check_image_jump(unwrapped, wrapped, np.arange(1, 21))
        with self.assertRaisesRegex(ValueError, "frames"):
            diagnostic.check_image_jump(unwrapped, wrapped, np.arange(20))


if __name__ == "__main__":
    unittest.main()
