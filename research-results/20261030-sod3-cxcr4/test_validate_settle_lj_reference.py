#!/usr/bin/env python3
"""Checks on the prespecified forced-SETTLE diagnostic and saved reference."""

import hashlib
import json
from pathlib import Path
import unittest

import numpy as np

from constraint_virial_prototype import KJ_MOL_NM3_TO_BAR, evaluate
from validate_settle_lj_reference import BOX, LIMITS, lj_terms


FOLDER = Path(__file__).parent / "gates/20261105/dispersion"


class SettleLJTests(unittest.TestCase):
    def test_lj_force_energy_and_virial_for_known_separation(self):
        x = np.asarray([[1, 1, 1], [1.09572, 1, 1], [0.976, 1.09266, 1], [1.4, 1, 1]])
        energy, force, virial = lj_terms(x)
        self.assertAlmostEqual(energy, -0.2340834617614746, places=11)
        self.assertAlmostEqual(force[0, 0], 2.75101947784424, places=10)
        np.testing.assert_allclose(force.sum(axis=0), 0, atol=1e-14)
        self.assertAlmostEqual(virial[0, 0], -0.4*force[0, 0], places=12)
        x[3] = x[0]
        with self.assertRaisesRegex(ValueError, "separation"):
            lj_terms(x)

    def test_saved_reference_matches_prospective_limits(self):
        data = json.loads((FOLDER / "settle-lj-reference.json").read_text())
        for name, expected in data["inputs_sha256"].items():
            self.assertEqual(hashlib.sha256((FOLDER / name).read_bytes()).hexdigest(), expected)
        self.assertEqual(hashlib.sha256((FOLDER / "SETTLE_FORCE_PROTOCOL.md").read_bytes()).hexdigest(),
                         data["protocol_sha256"])
        state = data["input"]
        energy, forces, virial = lj_terms(np.asarray(state["positions_nm"]))
        np.testing.assert_allclose(forces, data["gromacs_physical_forces_kj_mol_nm"],
                                   rtol=0, atol=LIMITS["max_force_component_difference_kj_mol_nm"])
        self.assertLess(abs(energy - data["gromacs_lj_energy_kj_mol"]), LIMITS["energy_difference_kj_mol"])
        tensor = (np.asarray(evaluate(state)["kinetic_plus_constraint_pressure_tensor_bar"])
                  + virial / np.prod(BOX) * KJ_MOL_NM3_TO_BAR)
        np.testing.assert_allclose(tensor, data["gromacs_pressure_tensor_bar"], rtol=0,
                                   atol=LIMITS["max_pressure_component_difference_bar"])


if __name__ == "__main__":
    unittest.main()
