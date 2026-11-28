"""Exercise mesh comparison on a small, non-CXCR4 force array."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from endpoint_reference import GRIDS, compare, read, sha, write


class MeshComparisonTests(unittest.TestCase):
    def compare_arrays(self, coarse, fine):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            frame = directory / "frame.npz"
            np.savez(frame, q=np.zeros((2, 3)))
            info = directory / "input.json"
            write(info, {"atoms": 2, "frame_sha256": sha(frame)})
            for level, array in (("coarse", coarse), ("fine", fine)):
                path = directory / (level + ".npy")
                np.save(path, array)
                write(directory / (level + ".json"), {"input_sha256": sha(info), "forces_sha256": sha(path),
                                                      "mesh": GRIDS[level]})
            compare(directory)
            return read(directory / "convergence.json")

    def test_nonreference_size_and_component_failure(self):
        fine = np.zeros((2, 3))
        self.assertTrue(self.compare_arrays(fine, fine)["passed"])
        coarse = fine.copy()
        coarse[1, 2] = .002
        result = self.compare_arrays(coarse, fine)
        self.assertFalse(result["passed"])
        self.assertEqual(result["components"], 6)
        self.assertEqual([(f["atom_one_based"], f["axis"]) for f in result["failures"]], [(2, "z")])

    def test_rejects_broadcast_or_nonfinite_arrays(self):
        for bad in (np.zeros((1, 3)), np.full((2, 3), np.nan)):
            with self.subTest(shape=bad.shape), self.assertRaisesRegex(ValueError, "incomplete mesh"):
                self.compare_arrays(bad, np.zeros((2, 3)))


if __name__ == "__main__":
    unittest.main()
