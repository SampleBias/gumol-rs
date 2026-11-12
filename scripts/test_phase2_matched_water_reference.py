"""Integration check for the matched water reference momentum convention."""
from pathlib import Path
import tempfile
import unittest

import phase2
import phase2_matched_water_reference as reference


class MatchedWaterReferenceTests(unittest.TestCase):
    def test_every_step_projection_preserves_constraints_and_internal_temperature(self):
        fixture = phase2.ROOT/'dev_archive/generated/phase2-recovery-20261110/water-fixture'
        grid_path = phase2.ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/ensemble-reference-resource-followup-v4.json'
        if not fixture.is_dir():
            self.skipTest('prepared local water fixture is unavailable')
        grid = phase2.load_json(grid_path.read_text())
        with tempfile.TemporaryDirectory() as directory:
            rows, checkpoints, projection = reference.reference_run(
                fixture, 1, (20270101, 20270102, 20270103), grid,
                10, 5, (5, 10), Path(directory)/'progress.jsonl')
        self.assertEqual([r['step'] for r in rows], [0, 5, 10])
        self.assertEqual([r['step'] for r in checkpoints], [5, 10])
        self.assertEqual(projection['steps'], 10)
        self.assertAlmostEqual(rows[0]['internal_temperature_681_dof_k'], 303.15, places=8)
        self.assertTrue(all(r['sampled_constraint_max_relative_error'] <= 1e-4 for r in rows))
        self.assertTrue(all(r['translation_kinetic_kj_mol']/r['velocity_kinetic_kj_mol'] < 1e-20
                            for r in rows))


if __name__ == '__main__':
    unittest.main()
