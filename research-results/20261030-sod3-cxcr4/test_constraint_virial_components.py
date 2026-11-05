#!/usr/bin/env python3
"""Component diagnostic checks against the dense and GROMACS references."""

import json
from pathlib import Path
import unittest

import numpy as np

from constraint_virial_components import evaluate
from constraint_virial_prototype import evaluate as dense


class ComponentDiagnosticTests(unittest.TestCase):
    def test_coupled_water_matches_dense_and_gromacs(self):
        directory = Path(__file__).parent / "gates/20261105/dispersion"
        state = json.loads((directory / "water-initial-snapshot.json").read_text())
        expected = json.loads((directory / "water-constraint-prototype.json").read_text())
        result = evaluate(state)
        np.testing.assert_allclose(result["constraint_virial_kj_mol"],
                                   dense(state)["constraint_virial_kj_mol"], atol=1e-12)
        np.testing.assert_allclose(result["kinetic_plus_constraint_pressure_tensor_bar"],
                                   expected["timestep_results"][1]["gromacs_pressure_tensor_bar"],
                                   rtol=0, atol=1e-5)

    def test_disconnected_components_and_free_atom_match_dense(self):
        data = {"positions_nm": [[1, 1, 1], [2, 1, 1], [4, 1, 1], [5, 1, 1], [7, 1, 1]],
                "velocities_nm_ps": [[0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1], [3, 4, 5]],
                "masses_u": [1, 2, 3, 4, 5], "nonconstraint_forces_kj_mol_nm": [[0, 0, 0]] * 5,
                "box_nm": [20, 20, 20], "constraints": [[0, 1], [3, 2]]}
        result = evaluate(data)
        self.assertEqual(result["components"], 2)
        for key in ("constraint_virial_kj_mol", "kinetic_plus_constraint_pressure_tensor_bar"):
            np.testing.assert_allclose(result[key], dense(data)[key], atol=1e-12)

    def test_forced_coupled_water_is_invariant_under_periodic_image_and_order(self):
        directory = Path(__file__).parent / "gates/20261105/dispersion"
        state = json.loads((directory / "water-initial-snapshot.json").read_text())
        state["nonconstraint_forces_kj_mol_nm"] = [[12, -4, 1], [-3, 2, 5], [7, 8, -9]]
        expected = dense(state)
        result = evaluate(state)
        for key in ("constraint_virial_kj_mol", "kinetic_plus_constraint_pressure_tensor_bar"):
            np.testing.assert_allclose(result[key], expected[key], rtol=0, atol=1e-12)
        # Change the periodic image of one atom and reverse the constraint order.
        state["positions_nm"][0][0] += state["box_nm"][0]
        state["constraints"] = [pair[::-1] for pair in state["constraints"][::-1]]
        image_result = evaluate(state)
        np.testing.assert_allclose(image_result["constraint_virial_kj_mol"],
                                   expected["constraint_virial_kj_mol"], rtol=0, atol=1e-12)

    def test_more_than_128_constraints_and_failure_conditions(self):
        n = 130
        data = {"positions_nm": [[2 * i, 0, 0] for i in range(2 * n)],
                "velocities_nm_ps": [[0, 0, 0]] * (2 * n), "masses_u": [1] * (2 * n),
                "nonconstraint_forces_kj_mol_nm": [[0, 0, 0]] * (2 * n),
                "box_nm": [1000, 1000, 1000], "constraints": [[2*i, 2*i+1] for i in range(n)]}
        self.assertEqual(evaluate(data)["components"], n)
        data["constraints"].append([1, 0])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            evaluate(data)
        data["constraints"] = [[i, i+1] for i in range(130)]
        with self.assertRaisesRegex(ValueError, "exceeds"):
            evaluate(data)


if __name__ == "__main__":
    unittest.main()
