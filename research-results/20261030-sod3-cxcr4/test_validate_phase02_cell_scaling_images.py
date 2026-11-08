import copy
import hashlib
import json
import math
from pathlib import Path
import unittest

import validate_phase02_cell_scaling_images as validation


def output():
    frames = []
    for step, length in enumerate([40.0, 40.0, 39.6, 39.2]):
        frames.append({"step": step, "positions_a": [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
                       "velocities_a_fs": [[0.0] * 3 for _ in range(2)], "cell_a": [length] * 3,
                       "bond_a": 1.0, "pressure_internal": 0.0,
                       "stress_internal": [[0.0] * 3 for _ in range(3)]})
    translated = copy.deepcopy(frames)
    for frame in translated:
        frame["positions_a"][1][0] += frame["cell_a"][0]
    case = {"wrapped": frames, "translated": translated}
    return {"schema_version": 1, "isotropic": case, "semi_isotropic": copy.deepcopy(case)}


class ImageComparisonTests(unittest.TestCase):
    def test_accepts_equivalent_images_and_detects_displacement(self):
        data = output()
        self.assertEqual(validation.check(data)["status"], "passed")
        data["isotropic"]["translated"][2]["positions_a"][1][1] += 0.001
        result = validation.check(data)
        self.assertEqual(result["status"], "failed")
        self.assertGreater(result["cases"]["isotropic"]["failed"], 0)

    def test_rejects_nonfinite_wrong_shape_and_missing_scaling(self):
        for mutation in ("nan", "shape", "scaling"):
            data = output()
            if mutation == "nan":
                data["isotropic"]["wrapped"][2]["velocities_a_fs"][0][0] = math.nan
            elif mutation == "shape":
                data["isotropic"]["wrapped"][2]["positions_a"] = []
            else:
                data["isotropic"]["wrapped"][2]["cell_a"] = [40.0] * 3
            with self.subTest(mutation=mutation), self.assertRaises(ValueError):
                validation.check(data)

    def test_settle_reference_pins_and_embedded_copies(self):
        here = Path(__file__).resolve().parent
        gate = here / "gates/20261107/phase-02-engine"
        embedded = here.parents[1] / "gumol-sim/data/constraint_impulses"
        for name in ("cell-scale-settle-fixture.json", "cell-scale-settle-reference.json"):
            self.assertEqual((gate / name).read_bytes(), (embedded / name).read_bytes())
        reference = json.loads((gate / "cell-scale-settle-reference.json").read_text())
        for path, expected in reference["input_sha256"].items():
            self.assertEqual(hashlib.sha256((here / path).read_bytes()).hexdigest(), expected, path)
        self.assertTrue(any(error > 1e-8 for error in reference["legacy_position_errors_a"].values()))


if __name__ == "__main__":
    unittest.main()
