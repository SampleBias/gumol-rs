#!/usr/bin/env python3
"""Tests for study-case result validation and execution isolation."""
import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

spec = importlib.util.spec_from_file_location("case_runner", Path(__file__).with_name("run-cases.py"))
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


class RunnerTests(unittest.TestCase):
    def test_rejects_paths_outside_work_directory(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            for name in ("../outside", "/tmp/outside", ""):
                with self.assertRaises(ValueError):
                    runner.safe_path(root, name)

    def test_checks_json_cadence_finite_energies_and_xyz(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / "energy.dat").write_text("# header\n2 1 2 3\n4 2 3 5\n")
            (root / "trajectory.xyz").write_text("1\nframe\nAr 0 1 2\n1\nframe\nAr 1 2 3\n")
            step = {"json_equal": {"status": "ok", "completed_steps": 4}, "absent": ["missing"], "energy_steps": {"path": "energy.dat", "steps": [2, 4]}, "xyz_frames": {"path": "trajectory.xyz", "atoms": 1, "frames": 2}}
            result = subprocess.CompletedProcess([], 0, '{"status":"ok","completed_steps":4}\n', '')
            runner.check_cli(step, root, result)
            (root / "energy.dat").write_text("2 nan 2 3\n4 2 3 5\n")
            with self.assertRaises(ValueError):
                runner.check_cli(step, root, result)
            (root / "energy.dat").write_text("2 1 2 3\n4 2 3 5\n")
            (root / "trajectory.xyz").write_text("1\nframe\nAr 0 1 2\n")
            with self.assertRaises(ValueError):
                runner.check_cli(step, root, result)

    def test_rejects_multiple_json_objects_and_wrong_type(self):
        with tempfile.TemporaryDirectory() as temp:
            step = {"json_equal": {"status": "ok", "completed_steps": 1}}
            for value in ('{"status":"ok","completed_steps":1}\n{}\n', '{"status":"ok","completed_steps":true}\n'):
                with self.assertRaises(ValueError):
                    runner.check_cli(step, Path(temp), subprocess.CompletedProcess([], 0, value, ""))

    def test_catalog_validates(self):
        cases = runner.load_cases()
        self.assertTrue(any(case["id"] == "gpu_agreement" for case in cases))
        self.assertGreaterEqual(len(cases), 15)

    def test_empty_cargo_test_is_a_failure_and_gpu_is_required(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "source"
            source.mkdir()
            (source / "case.toml").write_text("schema_version = 1\n")
            case = {"id": "gpu_case", "title": "GPU", "difficulty": "hard", "classification": "software", "features": [], "reference": "test", "seed": "none", "suites": ["gpu"], "directory": source, "steps": [{"name": "check", "kind": "cargo", "args": ["test"], "exit_code": 0}]}
            empty = subprocess.CompletedProcess([], 0, "test result: ok. 0 passed; 0 failed; 0 ignored;\n", "")
            with patch.object(runner, "command", return_value=empty) as command:
                result = runner.run_case(case, root / "results", None, 5)
            self.assertEqual(result["status"], "fail")
            self.assertIn("without running", result["steps"][0]["error"])
            self.assertEqual(command.call_args.args[2]["GUMOL_REQUIRE_GPU"], "1")

    def test_timeout_terminates_command(self):
        with tempfile.TemporaryDirectory() as temp:
            with self.assertRaises(subprocess.TimeoutExpired):
                runner.command([sys.executable, "-c", "import time; time.sleep(10)"], Path(temp), os.environ.copy(), 1)


if __name__ == "__main__":
    unittest.main()
