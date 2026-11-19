import json
import tempfile
import unittest
from pathlib import Path

import phase2_gpu_pilot_energy_reference as reference


class EnergyReferenceTests(unittest.TestCase):
    def test_energy_and_mesh_convergence_both_required(self):
        self.assertTrue(reference.compare(100.0, 100.00001, 100.0)['passed'])
        self.assertFalse(reference.compare(100.1, 100.0, 100.0)['passed'])
        self.assertFalse(reference.compare(100.0, 100.1, 100.0)['passed'])
        with self.assertRaises(ValueError):
            reference.compare(float('nan'), 100.0, 100.0)

    def test_saved_geometry_must_have_the_expected_boundary_step(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'frames.jsonl'
            path.write_text('\n'.join(json.dumps({'step': n}) for n in [500, 600, 1000]))
            self.assertEqual(reference.load_frame(path, 1000, final=True)['step'], 1000)
            with self.assertRaises(ValueError):
                reference.load_frame(path, 999, final=True)


if __name__ == '__main__':
    unittest.main()
