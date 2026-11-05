#!/usr/bin/env python3
"""Independent checks for the discrete impulse diagnostic."""

import json
from pathlib import Path
import unittest

import numpy as np

from constraint_step_impulses import step
from constraint_virial_prototype import evaluate


def dimer():
    return {"positions_nm": [[1, 1, 1], [2, 1, 1]],
            "velocities_nm_ps": [[0, -1 / 3, 0], [0, 2 / 3, 0]],
            "masses_u": [2, 1], "nonconstraint_forces_kj_mol_nm": [[0, 0, 0], [0, 0, 0]],
            "box_nm": [10, 10, 10], "constraints": [[0, 1]]}


class StepImpulseTests(unittest.TestCase):
    def test_rotating_dimer_step_and_small_timestep_limit(self):
        data = dimer()
        reference = np.asarray(evaluate(data)["constraint_virial_kj_mol"])
        errors = []
        for dt in (0.01, 0.001):
            result = step(data, dt, data["nonconstraint_forces_kj_mol_nm"])
            x = np.asarray(result["positions_nm"])
            v = np.asarray(result["velocities_nm_ps"])
            np.testing.assert_allclose(np.linalg.norm(x[0] - x[1]), 1.0, atol=1e-12)
            np.testing.assert_allclose(2*v[0] + v[1], [0, 0, 0], atol=1e-12)
            self.assertLess(result["max_radial_velocity_nm2_ps"], 1e-12)
            errors.append(np.linalg.norm(np.asarray(result["candidate_step_average_virial_kj_mol"]) - reference))
        self.assertLess(errors[1], errors[0] / 5)

    def test_coupled_water_projection_and_periodic_image(self):
        path = Path(__file__).parent / "gates/20261105/dispersion/water-initial-snapshot.json"
        data = json.loads(path.read_text())
        first = step(data, 0.0001, data["nonconstraint_forces_kj_mol_nm"])
        self.assertLess(first["max_squared_distance_residual_nm2"], 1e-12)
        self.assertLess(first["max_radial_velocity_nm2_ps"], 1e-12)
        data["positions_nm"][0][0] += data["box_nm"][0]
        data["constraints"] = [p[::-1] for p in data["constraints"][::-1]]
        second = step(data, 0.0001, data["nonconstraint_forces_kj_mol_nm"])
        np.testing.assert_allclose(first["candidate_step_average_virial_kj_mol"],
                                   second["candidate_step_average_virial_kj_mol"], atol=2e-9, rtol=0)

    def test_external_constant_force_and_bad_timestep(self):
        data = dimer()
        data["velocities_nm_ps"] = [[0, 0, 0], [0, 0, 0]]
        data["nonconstraint_forces_kj_mol_nm"] = [[2, 0, 0], [0, 0, 0]]
        result = step(data, 0.001, data["nonconstraint_forces_kj_mol_nm"])
        self.assertAlmostEqual(result["candidate_step_average_virial_kj_mol"][0][0], 2/3, places=8)
        with self.assertRaisesRegex(ValueError, "timestep"):
            step(data, 0, data["nonconstraint_forces_kj_mol_nm"])


if __name__ == "__main__":
    unittest.main()
