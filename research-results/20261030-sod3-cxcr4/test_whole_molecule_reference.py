"""Checks for the independent reference input and result readers."""

import hashlib
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import restore_gromacs_reference as restore
import validate_whole_molecule_gromacs as comparison


class ReferenceChecks(unittest.TestCase):
    def test_gro_round_trip_and_invalid_atom_order(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "frames.gro"
            frame = comparison.gro_frame([[1, 2, 3], [9, 8, 7]], [10, 10, 10], 0)
            path.write_text(frame)
            np.testing.assert_allclose(comparison.read_gro(path, 2, 1), [[[1, 2, 3], [9, 8, 7]]])
            rows = frame.splitlines()
            rows[2] = rows[2][:15] + f"{2:5d}" + rows[2][20:]
            path.write_text("\n".join(rows) + "\n")
            with self.assertRaisesRegex(ValueError, "atom order"):
                comparison.read_gro(path, 2, 1)

    def test_gro_rejects_missing_frame_and_nonfinite_coordinates(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "frames.gro"
            path.write_text(comparison.gro_frame([[1, 2, 3]], [10, 10, 10], 0))
            with self.assertRaisesRegex(ValueError, "frame count"):
                comparison.read_gro(path, 1, 2)
            path.write_text(comparison.gro_frame([[float("nan"), 2, 3]], [10, 10, 10], 0))
            with self.assertRaisesRegex(ValueError, "coordinates"):
                comparison.read_gro(path, 1, 1)

    def test_xvg_rejects_wrong_times_and_nonfinite_values(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "values.xvg"
            path.write_text("# comment\n0 0.1\n1 0.2\n")
            np.testing.assert_allclose(comparison.read_xvg(path, 2), [1, 2])
            path.write_text("0 0.1\n2 0.2\n")
            with self.assertRaisesRegex(ValueError, "times"):
                comparison.read_xvg(path, 2)
            path.write_text("0 nan\n1 0.2\n")
            with self.assertRaisesRegex(ValueError, "values"):
                comparison.read_xvg(path, 2)

    def test_package_download_checks_hash_and_origin(self):
        payload = b"test package"
        package = {"url": "https://conda.anaconda.org/conda-forge/linux-64/test.conda", "sha256": hashlib.sha256(payload).hexdigest()}
        with tempfile.TemporaryDirectory() as temporary, patch.object(restore.urllib.request, "urlopen", side_effect=lambda *args, **kwargs: io.BytesIO(payload)):
            directory = Path(temporary)
            self.assertEqual(restore.download_verified(package, directory).read_bytes(), payload)
            wrong = dict(package, url=package["url"].replace("test.conda", "wrong.conda"), sha256="0" * 64)
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                restore.download_verified(wrong, directory)
            with self.assertRaisesRegex(ValueError, "unsupported package URL"):
                restore.download_verified(dict(package, url="https://example.org/test.conda"), directory)


if __name__ == "__main__":
    unittest.main()
