"""CPU-only tests for pilot validation; fixtures are not GPU measurements."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

spec = importlib.util.spec_from_file_location(
    "pilot_summary", Path(__file__).with_name("summarize-pilot.py"))
pilot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pilot)


def fixtures():
    cpu = dict(schema_version=1, synthetic=True, workload="lj", atoms=1000,
               steps=100, gpu_requested=False, gpu_force_calls=0,
               gpu_fallback_calls=0, gpu_errors=0, elapsed_ms=200.0,
               total_ms=300.0, physical_fs=1.0, max_force_error=0.0,
               initial_energy=-1000.0, final_energy=-1000.0, frenkel_pairs=0)
    gpu = dict(cpu, gpu_requested=True, gpu_force_calls=102,
               elapsed_ms=100.0, total_ms=200.0)
    return cpu, gpu


class PilotTests(unittest.TestCase):
    def test_accepts_matching_strict_pair(self):
        pilot.validate_pair(*fixtures())

    def test_rejects_fallback_and_missing_execution(self):
        cpu, gpu = fixtures()
        for change in (dict(gpu_fallback_calls=1), dict(gpu_force_calls=0),
                       dict(gpu_errors=1), dict(gpu_requested=False)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                pilot.validate_pair(cpu, dict(gpu, **change))

    def test_rejects_mismatched_physics_or_nonfinite_values(self):
        cpu, gpu = fixtures()
        for change in (dict(final_energy=-900.0), dict(frenkel_pairs=1),
                       dict(physical_fs=0.5), dict(elapsed_ms=float("nan"))):
            with self.subTest(change=change), self.assertRaises(ValueError):
                pilot.validate_pair(cpu, dict(gpu, **change))

    def test_complete_matrix_and_missing_result(self):
        cpu, gpu = fixtures()
        with tempfile.TemporaryDirectory(prefix="gumol-pilot-test-") as directory:
            root = Path(directory)
            for workload in ("lj", "cascade", "charged"):
                for atoms in (1000, 10000, 100000):
                    for repeat in (1, 2, 3):
                        for backend, data in (("cpu", cpu), ("gpu", gpu)):
                            path = root / f"{workload}-{atoms}-{backend}-{repeat}.json"
                            path.write_text(json.dumps(dict(data, workload=workload, atoms=atoms)))
            rows = pilot.summarize(root)
            self.assertEqual(len(rows), 9)
            self.assertTrue(all(row[4] == 2.0 for row in rows))
            path.unlink()
            with self.assertRaises(FileNotFoundError):
                pilot.summarize(root)


if __name__ == "__main__":
    unittest.main()
