import copy
import math
import unittest

import numpy as np

from analyze_phase02_projected_barostat_frames import MASS, TARGET, project, vectors
from validate_phase02_barostat_output_phase import compare
from validate_phase02_rigid_water_pressure import rigid_pressure


def control():
    p = [1.2, 1.3, 1.4, 1.26, 1.38, 1.4, 1.152, 1.336, 1.48]
    v = [0.02, -0.01, 0.015, -0.02, 0.02, 0.015, 0.002, -0.034, 0.015]
    scale = [0.9998, 0.9998, 0.9999]
    off = {"mode": "off", "position": [[0, *p], [0.001, *p]], "velocity": [[0, *v], [0.001, *v]],
           "box": [[0, 4., 4., 4.], [0.001, 4., 4., 4.]]}
    on = copy.deepcopy(off)
    on["mode"] = "on"
    on["position"][1] = [0.001, *[x * scale[i % 3] for i, x in enumerate(p)]]
    on["box"][1] = [0.001, *[4 * x for x in scale]]
    return off, on


class OutputPhaseChecks(unittest.TestCase):
    def test_scaled_hypothesis_and_negative_control(self):
        off, on = control()
        self.assertEqual(compare(off, on, 1.)["status"], "passed")
        on["position"][1][1:] = off["position"][1][1:]
        self.assertEqual(compare(off, on, 1.)["status"], "failed")

    def test_rejects_bad_data_and_wrong_fixture(self):
        off, on = control()
        on["position"][1][2] = float("nan")
        with self.assertRaises(ValueError):
            compare(off, on, 1.)
        off, on = control()
        on["box"][1].pop()
        with self.assertRaises(ValueError):
            compare(off, on, 1.)
        off, on = control()
        for data in (off, on):
            data["velocity"][0][1] += 0.01
        self.assertEqual(compare(off, on, 1.)["status"], "failed")

    def test_dense_projection_restores_constraints_and_mass_center(self):
        old = np.array([[12., 13., 14.], [12.6, 13.8, 14.], [11.52, 13.36, 14.8]])
        old_box = np.array([40., 40., 40.])
        scale = np.array([0.9998, 0.9998, 0.9999])
        trial = old * scale
        projected, count = project(trial, old_box * scale, old, old_box)
        self.assertGreater(count, 0)
        self.assertLess(np.max(np.abs(np.linalg.norm(vectors(projected, old_box * scale), axis=1) - TARGET)), 1e-10)
        np.testing.assert_allclose(np.sum(projected * MASS[:, None], axis=0),
                                   np.sum(trial * MASS[:, None], axis=0), rtol=0, atol=1e-12)
        self.assertGreater(np.max(np.abs(projected - trial)), 1e-5)
        self.assertTrue(math.isfinite(float(projected[0, 0])))

    def test_rigid_pressure_invariants_and_bad_velocities(self):
        x = np.array([[1.2, 1.3, 1.4], [1.26, 1.38, 1.4], [1.152, 1.336, 1.48]])
        v = np.array([[.02, -.01, .015], [-.02, .02, .015], [.002, -.034, .015]])
        box = [4., 4., 4.]
        pressure = rigid_pressure(x, v, box)
        shifted = rigid_pressure(x + [0.3, -0.2, 0.4], v, box)
        np.testing.assert_allclose(pressure["pressure_bar"], shifted["pressure_bar"], rtol=0, atol=1e-15)
        self.assertGreater(np.max(np.abs(pressure["constraint_virial_bar"])), 2e-5)
        stationary = rigid_pressure(x, np.zeros((3, 3)), box)
        np.testing.assert_allclose(stationary["pressure_bar"], np.zeros((3, 3)), atol=1e-15)
        v[1, 0] += 0.1
        with self.assertRaises(ValueError):
            rigid_pressure(x, v, box)


if __name__ == "__main__":
    unittest.main()
