"""Regression checks for reconstructed-frame serialization and force screens."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
from openmm import app, unit

from phase2_compare_reconstructed_popc import comparison
from phase2_compare_popc_source_gromacs import write_projected_g96
from phase2_popc_reference_geometry_audit import frame
from phase2_reconstruct_popc_frames import write_amber_coordinates


class ReconstructedPopcTests(unittest.TestCase):
    def test_projected_g96_preserves_order_box_and_coordinates(self):
        positions = np.array([[-0.123456789, 0.3, 0.5], [4.123456789, 1.1, 1.2]])
        text = ("TITLE\nfixture\nEND\nPOSITION\n"
                "    1 PA    C116       1    0.000000000    0.000000000    0.000000000\n"
                "    1 PA    H16R       2    0.000000000    0.000000000    0.000000000\n"
                "END\nBOX\n 4.000000000 4.200000000 5.000000000\nEND\n")
        with tempfile.TemporaryDirectory() as directory:
            original, result = Path(directory)/'original.g96', Path(directory)/'projected.g96'
            original.write_text(text)
            write_projected_g96(original,positions,result)
            actual,names,box = frame(result)
            np.testing.assert_allclose(actual, positions, atol=1e-9)
            np.testing.assert_allclose(box, [4,4.2,5])
            self.assertEqual(names,[('PA','C116'),('PA','H16R')])
            self.assertEqual(original.read_text(),text)

    def test_coordinate_round_trip_preserves_precision_and_cell(self):
        positions = np.asarray([[-0.123456789, 0.3, 0.5], [4.123456789, 1.1, 1.2]])
        box = np.asarray([4.0, 4.2, 5.0])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'frame.inpcrd'
            write_amber_coordinates(path,positions,box)
            restored = app.AmberInpcrdFile(str(path))
            actual = np.asarray(restored.positions.value_in_unit(unit.nanometer))
            self.assertLess(float(np.max(np.abs(actual-positions))), 6e-9)
            cell = np.asarray(restored.boxVectors.value_in_unit(unit.nanometer))
            np.testing.assert_allclose(cell, np.diag(box), atol=1e-8)

    def test_force_screen_detects_component_over_limit(self):
        expected = np.zeros((32512,3))
        actual = expected.copy()
        actual[0,0] = .011
        actual[1,1] = .009
        result = comparison(actual,expected,.01,1e-4)
        self.assertEqual(result['components_above_limit'],1)
        self.assertAlmostEqual(result['max_abs_error_kj_mol_nm'],.011)
        actual[2,1] = np.nan
        with self.assertRaises(ValueError):
            comparison(actual,expected,.01,1e-4)


if __name__ == '__main__':
    unittest.main()
