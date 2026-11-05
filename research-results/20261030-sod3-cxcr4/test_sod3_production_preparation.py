#!/usr/bin/env python3
"""Checks for water rotation and fail-closed open-shell SCF parsing."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from audit_sod3_metal_conformers import atom
from audit_sod3_mcpb_coordination import audit
from compare_synchronized_constraint_pressure import BOX, MASS, PAIRS, project_velocities
from prepare_sod3_water_orientations import prepare
from quick_open_shell_metal_smoke import check_output


ROOT = Path(__file__).parent
SOURCE = ROOT / "source/derived/sod3-capped-clusters-audited-20261105"


class ProductionPreparationTests(unittest.TestCase):
    @unittest.skipUnless(SOURCE.is_dir(), "local capped cluster inputs are absent")
    def test_mcpb_default_cutoff_identifies_unassigned_donors(self):
        states = ROOT / "gates/20261105/sod3-metal/candidate-states.toml"
        results = audit(SOURCE, states)["models"]
        self.assertEqual(len(results), 4)
        for model in results:
            zn = model["metals"]["ZN"]
            self.assertFalse(zn["missing_expected_at_cutoff"])
            self.assertEqual([(a["residue"], a["atom"]) for a in zn["unassigned_selected_at_cutoff"]],
                             [(127, "OD2")])
            copper = model["metals"]["CU"]
            self.assertFalse(copper["missing_expected_at_cutoff"])
            extras = [(a["residue"], a["atom"]) for a in copper["unassigned_selected_at_cutoff"]]
            expected = [(2128, "O")] if model["state"] == "oxidized-bridged" and model["water_present"] else []
            self.assertEqual(extras, expected)
        wet_oxidized = next(m for m in results if m["state"] == "oxidized-bridged" and m["water_present"])
        low, high = wet_oxidized["shared_cutoff_interval_A"]
        self.assertLess(high - low, 0.03)
        with self.assertRaisesRegex(ValueError, "positive"):
            audit(SOURCE, states, 0)

    def test_velocity_projection_enforces_coupled_constraints_and_conserves_momentum(self):
        path = ROOT / "gates/20261105/dispersion/water-initial-snapshot.json"
        snapshot = json.loads(path.read_text())
        x = np.asarray(snapshot["positions_nm"])
        v = np.asarray(snapshot["velocities_nm_ps"])
        v[0] += [0.03, 0.04, -0.02]
        projected, initial_error = project_velocities(x, v)
        self.assertGreater(initial_error, 1e-4)
        np.testing.assert_allclose(np.sum(MASS[:, None] * projected, axis=0),
                                   np.sum(MASS[:, None] * v, axis=0), atol=1e-14)
        for i, j in PAIRS:
            r = x[i] - x[j]
            r -= BOX * np.rint(r / BOX)
            self.assertLess(abs(np.dot(r, projected[i] - projected[j])), 1e-14)

    def test_open_shell_requires_convergence_even_if_normal_exit(self):
        good = ("NUMBER OF ALPHA ELECTRONS = 33\nNUMBER OF BETA ELECTRONS = 32\n"
                "REACH CONVERGENCE AFTER 51 CYCLES\nTOTAL ENERGY = -1.25\nNormal Termination\n")
        self.assertEqual(check_output(good), -1.25)
        with self.assertRaisesRegex(ValueError, "did not converge"):
            check_output(good.replace("REACH CONVERGENCE AFTER 51 CYCLES", "RAN OUT OF CYCLES. NO CONVERGENCE."))
        with self.assertRaisesRegex(ValueError, "electron"):
            check_output(good.replace("BETA ELECTRONS = 32", "BETA ELECTRONS = 31"))

    @unittest.skipUnless(SOURCE.is_dir(), "local capped cluster inputs are absent")
    def test_steric_rotations_preserve_every_nonwater_hydrogen_line(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            summary = prepare(SOURCE, out, samples=128, seed=20261105)
            self.assertEqual(len(summary["models"]), 2)
            for result in summary["models"]:
                self.assertGreater(result["nearest_environment_hydrogen_A"], 1.8)
                self.assertGreater(result["selected_minimum_normalized_distance"], 1)
                self.assertLess(result["max_water_distance_change_A"], 0.003)
                before = (SOURCE / result["source_file"]).read_text().splitlines()
                after = (out / result["file"]).read_text().splitlines()
                for a, b in zip(before, after):
                    if a.startswith(("ATOM  ", "HETATM")):
                        item = atom(a)
                        if item["chain"] == "F" and item["residue"] == "HOH" and item["name"] in ("H1", "H2"):
                            self.assertEqual(a[:30] + a[54:], b[:30] + b[54:])
                            continue
                    self.assertEqual(a, b)
            with self.assertRaises(FileExistsError):
                prepare(SOURCE, out, samples=10, seed=1)


if __name__ == "__main__":
    unittest.main()
