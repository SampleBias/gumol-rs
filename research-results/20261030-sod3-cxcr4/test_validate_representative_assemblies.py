"""Checks for the larger synthetic assembly comparison harness."""

import copy
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

import validate_representative_assemblies as reference


class RepresentativeAssemblyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture = json.loads(reference.FIXTURE.read_text())
        cls.case = cls.fixture["cases"][0]
        whole, raw = reference.frame_inputs(cls.fixture, cls.case)
        offsets = np.asarray(cls.fixture["local_offsets"])
        centers = np.asarray(cls.case["centers"])
        translation = np.asarray(cls.fixture["translation_per_frame"])
        deformation = np.asarray(cls.fixture["deformation_per_frame"])
        images = np.asarray([(centers[:, None, :] + offsets + step * (translation + deformation)).reshape(-1, 3) for step in range(5)])
        cls.gumol = {"id": cls.case["id"], "raw_frames": raw.tolist(), "coordinates": images.tolist(),
                     "rg_rmsd": [[1.0 + step * 0.01, step * 0.01] for step in range(5)], "rmsf": [0.01] * len(whole)}

    def test_fixture_wrap_and_generated_gro(self):
        whole, raw = reference.frame_inputs(self.fixture, self.case)
        self.assertEqual(raw.shape, (5, 12, 3))
        self.assertGreater(whole[4, 0], 30)
        self.assertLess(raw[0, 4, 0], 1)
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            reference.write_inputs(directory, self.fixture, self.case)
            decoded = reference.read_gro(directory / "wrapped.gro", 12, 5)
            np.testing.assert_allclose(decoded, raw, atol=0.0051, rtol=0)

    def test_agreement_and_different_component_image(self):
        expected = np.asarray(self.gumol["coordinates"])
        rg = np.asarray([row[0] for row in self.gumol["rg_rmsd"]])
        rmsd = np.asarray([row[1] for row in self.gumol["rg_rmsd"]])
        rmsf = np.asarray(self.gumol["rmsf"])
        cluster = expected - [30.0, 0, 0]
        result = reference.compare(self.fixture, self.case, self.gumol, cluster, rg, rmsd, rmsf)
        self.assertEqual(result["status"], "passed")
        changed = cluster.copy()
        changed[:, 4:8, 0] -= 30.0
        result = reference.compare(self.fixture, self.case, self.gumol, changed, rg, rmsd, rmsf)
        self.assertEqual(result["status"], "partial")
        self.assertFalse(result["gromacs_links_satisfied"])

    def test_nonfinite_rmsf_is_partial_and_never_serialized_as_nan(self):
        cluster = np.asarray(self.gumol["coordinates"])
        rg = np.asarray([row[0] for row in self.gumol["rg_rmsd"]])
        rmsd = np.asarray([row[1] for row in self.gumol["rg_rmsd"]])
        rmsf = np.asarray([float("nan")] + [0.01] * 11)
        result = reference.compare(self.fixture, self.case, self.gumol, cluster, rg, rmsd, rmsf)
        self.assertEqual(result["status"], "partial")
        self.assertEqual(result["gromacs_rmsf_status"], "nonfinite")
        self.assertIsNone(result["maximum_absolute_differences"]["rmsf_angstrom"])
        json.dumps(result, allow_nan=False)

    def test_rejects_altered_generated_frame(self):
        bad = copy.deepcopy(self.gumol)
        bad["raw_frames"][1][0][0] += 0.1
        cluster = np.asarray(self.gumol["coordinates"])
        rg = np.asarray([row[0] for row in self.gumol["rg_rmsd"]])
        rmsd = np.asarray([row[1] for row in self.gumol["rg_rmsd"]])
        with self.assertRaisesRegex(ValueError, "fixture generation"):
            reference.compare(self.fixture, self.case, bad, cluster, rg, rmsd, np.full(12, 0.01))


if __name__ == "__main__":
    unittest.main()
