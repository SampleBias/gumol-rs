#!/usr/bin/env python3
"""Checks for the diagnostic constraint-virial reference, not engine tests."""

import json
from pathlib import Path
import unittest

import numpy as np

from constraint_virial_prototype import KJ_MOL_NM3_TO_BAR, evaluate


class ConstraintVirialPrototypeTests(unittest.TestCase):
    def dimer(self):
        return {"positions_nm": [[1, 1, 1], [2, 1, 1]],
                "velocities_nm_ps": [[0, -1 / 3, 0], [0, 2 / 3, 0]],
                "masses_u": [2, 1], "nonconstraint_forces_kj_mol_nm": [[0, 0, 0], [0, 0, 0]],
                "box_nm": [10, 10, 10], "constraints": [[0, 1]]}

    def test_rotating_dimer_matches_closed_form(self):
        data = self.dimer()
        result = evaluate(data)
        virial = np.asarray(result["constraint_virial_kj_mol"])
        self.assertAlmostEqual(virial[0, 0], -2 / 3, places=12)
        self.assertAlmostEqual(np.trace(result["kinetic_plus_constraint_pressure_tensor_bar"]), 0, places=12)
        data["constraints"] = [[1, 0]]
        np.testing.assert_allclose(evaluate(data)["constraint_virial_kj_mol"], virial, atol=1e-12)

    def test_external_force_changes_constraint_reaction(self):
        data = self.dimer()
        data["velocities_nm_ps"] = [[0, 0, 0], [0, 0, 0]]
        data["nonconstraint_forces_kj_mol_nm"] = [[2, 0, 0], [0, 0, 0]]
        result = evaluate(data)
        self.assertAlmostEqual(result["constraint_virial_kj_mol"][0][0], 2 / 3, places=12)
        self.assertLess(result["max_linear_residual"], 1e-12)

    def test_three_site_state_matches_gromacs_within_diagnostic_precision(self):
        directory = Path(__file__).parent / "gates/20261105/dispersion"
        state = json.loads((directory / "water-initial-snapshot.json").read_text())
        expected = json.loads((directory / "water-constraint-prototype.json").read_text())
        reference = expected["timestep_results"][1]["gromacs_pressure_tensor_bar"]
        actual = evaluate(state)["kinetic_plus_constraint_pressure_tensor_bar"]
        np.testing.assert_allclose(actual, reference, rtol=0, atol=1e-5)

    def test_forced_dimer_matches_gromacs_at_initial_time(self):
        path = Path(__file__).parent / "gates/20261105/dispersion/forced-dimer-prototype.json"
        reference = json.loads(path.read_text())
        state = reference["input"]
        partial = np.asarray(evaluate(state)["kinetic_plus_constraint_pressure_tensor_bar"])
        bond = np.asarray(reference["nonconstraint_bond_virial_kj_mol"])
        actual = partial + bond / np.prod(state["box_nm"]) * KJ_MOL_NM3_TO_BAR
        np.testing.assert_allclose(actual, reference["gromacs_pressure_tensor_bar"], rtol=0, atol=1e-5)

    def test_rejects_duplicate_and_inconsistent_constraints(self):
        data = self.dimer()
        data["constraints"] = [[0, 1], [1, 0]]
        with self.assertRaisesRegex(ValueError, "duplicate"):
            evaluate(data)
        data = self.dimer()
        data["velocities_nm_ps"][0][0] = 1
        with self.assertRaisesRegex(ValueError, "velocities"):
            evaluate(data)


if __name__ == "__main__":
    unittest.main()
