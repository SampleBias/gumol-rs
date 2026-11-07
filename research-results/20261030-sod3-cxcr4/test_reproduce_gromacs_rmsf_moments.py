"""Checks for the fitted-coordinate and variance diagnostic."""

import ctypes
from pathlib import Path
import tempfile
import unittest

import numpy as np

import reproduce_gromacs_rmsf_moments as diagnostic


class RmsfMomentTests(unittest.TestCase):
    def setUp(self):
        libm = ctypes.CDLL("libm.so.6")
        self.fma = libm.fma
        self.fma.argtypes = [ctypes.c_double] * 3
        self.fma.restype = ctypes.c_double

    def test_catastrophic_cancellation_and_centered_control(self):
        frames = np.array([
            [[-0.50215420105168351, -0.034532251686857862, -0.049931216728868993]],
            [[-0.50215420105168351, -0.034532251686857855, -0.049931216728869007]],
        ])
        result = diagnostic.moments(frames, self.fma)[0]
        self.assertLess(result["moment_trace_nm2"], 0)
        self.assertGreaterEqual(result["centered_variance_nm2"], 0)
        self.assertLess(result["centered_variance_nm2"], 1e-30)

    def test_centered_variance_recovers_real_motion(self):
        frames = np.array([[[10.0, 0.0, 0.0]], [[10.2, 0.0, 0.0]]])
        result = diagnostic.moments(frames, self.fma)[0]
        self.assertAlmostEqual(result["centered_variance_nm2"], 0.01)
        self.assertAlmostEqual(result["moment_trace_nm2"], 0.01)
        with self.assertRaises(ValueError):
            diagnostic.moments(np.array([[[float("nan"), 0, 0]]]), self.fma)

    def test_trace_rejects_missing_extra_and_nonfinite_rows(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "trace"
            path.write_text("frame 1\n0 1 2 3\nframe 1\n0 4 5 6\n")
            np.testing.assert_array_equal(diagnostic.read_trace(path, 2, 1), [[[1, 2, 3]], [[4, 5, 6]]])
            with self.assertRaises(ValueError):
                diagnostic.read_trace(path, 1, 1)
            path.write_text("frame 1\n0 nan 2 3\n")
            with self.assertRaises(ValueError):
                diagnostic.read_trace(path, 1, 1)
            path.write_text("frame 1\n")
            with self.assertRaises(ValueError):
                diagnostic.read_trace(path, 1, 1)


if __name__ == "__main__":
    unittest.main()
