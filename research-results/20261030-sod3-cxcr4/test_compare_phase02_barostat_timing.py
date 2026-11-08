import copy
import math
from pathlib import Path
import tempfile
import unittest

import compare_phase02_barostat_timing as validation


def sample():
    zero = [[0.0] * 3 for _ in range(3)]
    identity = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    positions = [[10.0, 10.0, 10.0], [10.8, 10.6, 10.0]]
    velocities = [[0.0] * 3 for _ in range(2)]
    impulse = {name: copy.deepcopy(zero) for name in ("position_virial_kj_mol", "velocity_virial_kj_mol", "sum_virial_kj_mol")}
    trace = {"timestep_fs": 1.0, "previous_cell_a": [40.0] * 3, "current_cell_a": [40.0] * 3,
             "applied_scale": identity, "next_scale": copy.deepcopy(identity), "feedback_tensor_bar": zero,
             "feedback_positions_a": positions, "feedback_velocities_a_fs": velocities, "constraint_impulse": impulse}
    frames = [{"step": step, "time_ps": step * 0.001, "cell_a": [40.0] * 3,
               "positions_a": copy.deepcopy(positions), "velocities_a_fs": copy.deepcopy(velocities),
               "pressure_bar": 0.0, "trace": None if step == 0 else copy.deepcopy(trace)} for step in range(4)]
    return {"schema_version": 1, "dt_fs": 1.0, "coupling": "isotropic", "frames": frames}


class BarostatTimingTests(unittest.TestCase):
    def test_rejects_bad_trace_and_particle_data(self):
        validation.validate_gumol(sample(), 1.0, "isotropic")
        for mutation in ("bool", "nan", "shape", "impulse", "cell", "feedback"):
            data = sample()
            trace = data["frames"][1]["trace"]
            if mutation == "bool":
                data["frames"][1]["positions_a"][0][0] = True
            elif mutation == "nan":
                data["frames"][1]["pressure_bar"] = math.nan
            elif mutation == "shape":
                trace["feedback_tensor_bar"] = []
            elif mutation == "impulse":
                trace["constraint_impulse"]["sum_virial_kj_mol"][0][0] = 0.1
            elif mutation == "cell":
                trace["current_cell_a"][0] = 39.0
            else:
                trace["feedback_positions_a"][0][0] += 0.1
            with self.subTest(mutation=mutation), self.assertRaises(ValueError):
                validation.validate_gumol(data, 1.0, "isotropic")

    def test_xvg_requires_four_finite_rows_and_columns(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "data.xvg"
            path.write_text("# comment\n0 1\n1 2\n2 3\n3 4\n")
            self.assertEqual(len(validation.xvg(path, 2)), 4)
            for text in ("0 1\n", "0 1\n1 nan\n2 3\n3 4\n", "0 1 2\n1 2 3\n2 3 4\n3 4 5\n"):
                path.write_text(text)
                with self.subTest(text=text), self.assertRaises(ValueError):
                    validation.xvg(path, 2)


if __name__ == "__main__":
    unittest.main()
