import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from screen_popc_area import area_per_lipid, screen


def manifest(means=(62., 63., 64., 65., 66.)):
    replicas = []
    for i, mean in enumerate(means):
        length = math.sqrt(64 * mean)
        frames = [{"time_ps": time, "a_angstrom": [length, 0., 0.], "b_angstrom": [0., length, 0.]}
                  for time in (100., 25100., 50100.)]
        replicas.append({"id": f"replica-{i+1}", "seed": i + 1, "equilibration_end_ps": 100., "frames": frames})
    return {"schema_version": 1, "temperature_k": 303.15, "leaflet_lipid_counts": [64, 64], "replicas": replicas}


class PopcAreaScreenChecks(unittest.TestCase):
    def test_numeric_screen_and_skew_cell(self):
        report = screen(manifest())
        self.assertEqual(report["numeric_screen"], "passed")
        self.assertEqual(report["study_gate"], "not evaluated")
        self.assertAlmostEqual(report["mean_area_angstrom2"], 64.)
        self.assertAlmostEqual(report["interval_half_width_angstrom2"], 2.7764451051977987 * math.sqrt(.5))
        self.assertAlmostEqual(area_per_lipid([64., 0., 0.], [10., 64., 0.], 128), 64.)

    def test_numeric_failures_are_not_discarded(self):
        self.assertEqual(screen(manifest((74.,) * 5))["numeric_screen"], "failed")
        self.assertEqual(screen(manifest((60., 60., 64., 68., 68.)))["numeric_screen"], "failed")

    def test_rejects_duplicate_identity_and_wrong_design(self):
        data = manifest()
        data["replicas"][1]["seed"] = data["replicas"][0]["seed"]
        with self.assertRaises(ValueError):
            screen(data)
        data = manifest()
        data["replicas"][1]["id"] = data["replicas"][0]["id"]
        with self.assertRaises(ValueError):
            screen(data)
        for field, value in (("temperature_k", 310.15), ("leaflet_lipid_counts", [64, 63]), ("replicas", [])):
            data = manifest()
            data[field] = value
            with self.assertRaises(ValueError):
                screen(data)

    def test_rejects_invalid_frames_times_and_geometry(self):
        data = manifest()
        data["replicas"][0]["frames"][1]["time_ps"] += 1
        with self.assertRaises(ValueError):
            screen(data)
        data = manifest()
        data["replicas"][0]["equilibration_end_ps"] = 101
        with self.assertRaises(ValueError):
            screen(data)
        data = manifest()
        data["replicas"][0]["frames"][2]["time_ps"] -= 1
        with self.assertRaises(ValueError):
            screen(data)
        data = manifest()
        data["replicas"][0]["frames"][0]["b_angstrom"] = [1., 0., 0.]
        with self.assertRaises(ValueError):
            screen(data)
        data = manifest()
        data["replicas"][0]["frames"][0]["a_angstrom"][0] = float("nan")
        with self.assertRaises(ValueError):
            screen(data)
        data = manifest()
        data["replicas"][0]["frames"][0]["time_ps"] = True
        with self.assertRaises(ValueError):
            screen(data)

    def test_cli_records_exact_input_hash(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "manifest.json"
            raw = json.dumps(manifest()).encode()
            path.write_bytes(raw)
            script = Path(__file__).with_name("screen_popc_area.py")
            run = subprocess.run([sys.executable, str(script), str(path)], check=True, capture_output=True, text=True)
            report = json.loads(run.stdout)
            self.assertEqual(report["manifest_sha256"], hashlib.sha256(raw).hexdigest())
            self.assertEqual(report["study_gate"], "not evaluated")
            self.assertEqual(path.read_bytes(), raw)


if __name__ == "__main__":
    unittest.main()
