import copy
import math
from pathlib import Path
import tempfile
import unittest

import compare_phase02_constraint_pressure_sync as validation


class PressureComparisonTests(unittest.TestCase):
    def setUp(self):
        snapshot = {"positions_nm": [[0.0] * 3 for _ in range(4)],
                    "velocities_nm_ps": [[0.0] * 3 for _ in range(4)],
                    "forces_kj_mol_nm": [[0.0] * 3 for _ in range(4)],
                    "uncorrected_stress_bar": [[0.0] * 3 for _ in range(3)]}
        self.valid = {"schema_version": 1, "dt_fs": 1.0, "initial": snapshot,
                      "final": copy.deepcopy(snapshot),
                      "step_average_constraint_virial_kj_mol": [[0.0] * 3 for _ in range(3)],
                      "volume_nm3": 27.0}

    def test_rejects_nonfinite_bool_shapes_and_wrong_identity(self):
        validation.validate_gumol(self.valid, 1.0)
        for path, value in [(("schema_version",), True), (("dt_fs",), True),
                            (("volume_nm3",), 27.0001), (("initial", "positions_nm"), [[0.0, 0.0, 0.0]]),
                            (("final", "forces_kj_mol_nm"), [[math.nan] * 3 for _ in range(4)]),
                            (("step_average_constraint_virial_kj_mol",), [[True] * 3 for _ in range(3)])]:
            result = copy.deepcopy(self.valid)
            target = result
            for key in path[:-1]:
                target = target[key]
            target[path[-1]] = value
            with self.subTest(path=path), self.assertRaises(ValueError):
                validation.validate_gumol(result, 1.0)

    def test_xvg_requires_exactly_two_finite_rows_and_columns(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "values.xvg"
            path.write_text('@ title "test"\n0 1 2\n1 2 3\n')
            self.assertEqual(validation.xvg(path, 3).shape, (2, 3))
            for content in ("0 1 2\n", "0 1 2\n1 nan 3\n", "0 1\n1 2\n"):
                path.write_text(content)
                with self.subTest(content=content), self.assertRaises(ValueError):
                    validation.xvg(path, 3)


if __name__ == "__main__":
    unittest.main()
