"""Checks for the multicomponent GROMACS comparison harness."""

import copy
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

import validate_assembly_gromacs as reference


class AssemblyGromacsReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture = json.loads(reference.FIXTURE.read_text())
        cls.case = cls.fixture["cases"][0]
        coords = np.asarray(cls.case["frames"], dtype=float)
        coords[:, 1:, 0] += 20.0
        cls.gumol = {"id": cls.case["id"], "coordinates": coords.tolist(),
                     "rg_rmsd": [[1.0, 0.0], [1.1, 0.1]], "rmsf": [0.1, 0.2, 0.3, 0.4]}

    def test_agreement_accepts_global_translation_and_rejects_wrong_image(self):
        coordinates = np.asarray(self.gumol["coordinates"])
        cluster = coordinates - [20.0, 0.0, 0.0]
        rg = np.asarray([1.0, 1.1])
        rmsd = np.asarray([0.0, 0.1])
        rmsf = np.asarray(self.gumol["rmsf"])
        result = reference.compare_case(self.case, self.gumol, cluster, rg, rmsd, rmsf)
        self.assertTrue(result["passed"])
        self.assertEqual(result["classification"], "within-limits")
        changed = cluster.copy()
        changed[:, 2:, 0] -= 20.0
        result = reference.compare_case(self.case, self.gumol, changed, rg, rmsd, rmsf)
        self.assertFalse(result["passed"])
        self.assertEqual(result["classification"], "outside-limits")
        self.assertFalse(result["gromacs_links_satisfied"][0][0])

    def test_agreement_rejects_nonfinite_values_and_bad_reference(self):
        cluster = np.asarray(self.gumol["coordinates"])
        rg = np.asarray([1.0, 1.1])
        rmsd = np.asarray([0.0, 0.1])
        rmsf = np.asarray([0.1, float("nan"), 0.3, 0.4])
        with self.assertRaisesRegex(ValueError, "non-finite"):
            reference.compare_case(self.case, self.gumol, cluster, rg, rmsd, rmsf)
        bad = copy.deepcopy(self.gumol)
        bad["coordinates"][0][0][0] += 0.1
        with self.assertRaisesRegex(ValueError, "reference"):
            reference.compare_case(self.case, bad, cluster, rg, rmsd, np.zeros(4))

    def test_probe_reports_different_images_and_nonfinite_rmsf_without_pass(self):
        case = self.fixture["cases"][1]
        expected = np.asarray(case["frames"], dtype=float)
        expected[:, 4:, 0] -= 20.0
        gumol = {"id": case["id"], "coordinates": expected.tolist(),
                 "rg_rmsd": [[1.0, 0.0], [1.0, 0.0]], "rmsf": [0.0] * 6}
        cluster = expected.copy()
        cluster[:, 2:4, 0] -= 20.0
        result = reference.compare_case(case, gumol, cluster, np.ones(2), np.zeros(2), np.asarray([float("nan")] * 5 + [0.0]))
        self.assertIsNone(result["passed"])
        self.assertEqual(result["classification"], "different-images")
        self.assertEqual(result["gromacs_rmsf_status"], "nonfinite")
        self.assertIsNone(result["maximum_absolute_differences"]["rmsf_angstrom"])
        self.assertFalse(result["gromacs_links_satisfied"][0][0])
        json.dumps(result, allow_nan=False)

    def test_rmsf_reader_preserves_probe_nonfinite_and_checks_atom_order(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "rmsf.xvg"
            path.write_text("1 0.0010\n2 -nan\n")
            with self.assertRaisesRegex(ValueError, "non-finite"):
                reference.read_rmsf(path, 2)
            values = reference.read_rmsf(path, 2, allow_nonfinite=True)
            self.assertAlmostEqual(values[0], 0.01)
            self.assertTrue(np.isnan(values[1]))
            path.write_text("1 0.0010\n1 0.0020\n")
            with self.assertRaisesRegex(ValueError, "rows"):
                reference.read_rmsf(path, 2, allow_nonfinite=True)

    def test_fixture_writer_preserves_input_atom_order(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            atoms = reference.fixture_inputs(self.case, self.fixture, directory)
            frames = reference.read_gro(directory / "wrapped.gro", atoms, 2)
            np.testing.assert_allclose(frames, np.asarray(self.case["frames"]), atol=0.0051)
            bad = copy.deepcopy(self.case)
            bad["reference_whole"] = [[0.0, 0.0, 0.0]] * 4
            with self.assertRaisesRegex(ValueError, "degenerate"):
                reference.fixture_inputs(bad, self.fixture, directory)

    def test_nonfinite_probe_makes_overall_result_partial(self):
        agreement = {"role": "agreement", "passed": True, "gromacs_rmsf_status": "finite"}
        probe = {"role": "policy-probe", "passed": None, "gromacs_rmsf_status": "nonfinite"}
        self.assertEqual(reference.comparison_status([agreement, probe]), "partial")
        self.assertEqual(reference.comparison_status([agreement, dict(probe, gromacs_rmsf_status="finite")]), "passed")
        self.assertEqual(reference.comparison_status([dict(agreement, passed=False), probe]), "failed")
        with self.assertRaisesRegex(ValueError, "no agreement"):
            reference.comparison_status([probe])


if __name__ == "__main__":
    unittest.main()
