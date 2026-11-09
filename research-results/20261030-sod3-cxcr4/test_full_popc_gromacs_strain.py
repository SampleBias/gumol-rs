"""Tests for the precision-sensitive GROMACS TRR read-back guard."""
from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np
from validate_full_popc_gromacs_strain import read_double_trr


class TrrReadbackTest(unittest.TestCase):
    def write(self, path, *, magic=1993, xsize=48, xyz_bytes=None):
        def integer(n):
            return struct.pack('>i', n)
        header = b''.join(integer(v) for v in (magic, 13, 12))+b'GMX_trn_file'
        header += b''.join(integer(v) for v in (0, 0, 72, 0, 0, 0, 0, xsize, 0, 48, 2, 0, 0))
        header += struct.pack('>dd', 0., 0.)
        box = np.diag([3., 4., 5.]).astype('>f8').tobytes()
        xyz = np.array([[.123456789123, 1., 2.], [2., 3., 4.]], dtype='>f8').tobytes()
        path.write_bytes(header+box+(xyz if xyz_bytes is None else xyz_bytes)+bytes(48))

    def test_double_coordinates_preserve_subnanometer_precision(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'state.trr'
            self.write(path)
            xyz, box = read_double_trr(path, 2)
            self.assertAlmostEqual(xyz[0, 0], .123456789123, places=14)
            np.testing.assert_allclose(box, np.diag([3., 4., 5.]))

    def test_rejects_unexpected_header_and_block_size(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'state.trr'
            self.write(path, magic=0)
            with self.assertRaisesRegex(ValueError, 'header'):
                read_double_trr(path, 2)
            self.write(path, xsize=24)
            with self.assertRaisesRegex(ValueError, 'layout'):
                read_double_trr(path, 2)

    def test_rejects_truncated_coordinates(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'state.trr'
            self.write(path)
            path.write_bytes(path.read_bytes()[:180])
            with self.assertRaisesRegex(ValueError, 'truncated'):
                read_double_trr(path, 2)


if __name__ == '__main__':
    unittest.main()
