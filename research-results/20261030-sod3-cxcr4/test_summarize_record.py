import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from summarize_record import summarize_record
from test_summarize_trajectory import REPORT


def descriptor(path, path_key="path"):
    data = path.read_bytes()
    return {path_key: str(path), "size": len(data), "sha256": hashlib.sha256(data).hexdigest()}


class RunSummaryTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.attempt = Path(self.temp.name)
        (self.attempt / "inputs").mkdir()
        (self.attempt / "outputs").mkdir()
        self.input = self.attempt / "inputs/original.toml"
        self.input.write_text("input")
        self.config = self.attempt / "inputs/simulation.toml"
        self.config.write_text("generated")
        self.report = self.attempt / "outputs/analysis.txt"
        self.report.write_text(REPORT)
        self.record_path = self.attempt / "record.json"
        self.record = {
            "schema_version": 1, "kind": "smoke", "state": "completed",
            "run_id": "test", "attempt_id": "1", "requested_steps": 30,
            "completed_steps": 30, "physical_time_fs": 3000,
            "inputs": [descriptor(self.input, "snapshot")],
            "generated_input": descriptor(self.config),
            "outputs": [{**descriptor(self.report), "type": "Analysis"}],
        }
        self.save()

    def save(self):
        self.record_path.write_text(json.dumps(self.record))

    def summarize(self):
        return summarize_record(self.record_path, "analysis.txt", 0, 2, 3)

    def test_summary_is_bound_to_record_and_analysis_report(self):
        result = self.summarize()
        self.assertEqual(result["metrics"]["distance"]["mean"], 4.0)
        self.assertEqual(result["run_provenance"]["record_sha256"], hashlib.sha256(self.record_path.read_bytes()).hexdigest())
        self.assertEqual(result["source_sha256"], self.record["outputs"][0]["sha256"])
        self.assertIsNone(result["run_provenance"]["input_verification"])
        self.assertIsNone(result["run_provenance"]["input_bundle"])
        cli = subprocess.run([sys.executable, str(Path(__file__).with_name("summarize_record.py")),
                              str(self.record_path), "analysis.txt", "--start-ps", "0",
                              "--terminal-start-ps", "2", "--end-ps", "3"],
                             capture_output=True, text=True, check=True)
        self.assertEqual(json.loads(cli.stdout), result)

    def test_refuses_changed_input_or_output(self):
        for path in (self.input, self.config, self.report):
            original = path.read_bytes()
            path.write_bytes(original + b"changed")
            with self.assertRaisesRegex(ValueError, "changed"):
                self.summarize()
            path.write_bytes(original)

    def test_refuses_incomplete_unknown_or_inconsistent_record(self):
        for key, value in [("state", "running"), ("kind", "screen"), ("schema_version", 2),
                           ("completed_steps", 29), ("physical_time_fs", None)]:
            original = self.record[key]
            self.record[key] = value
            self.save()
            with self.assertRaises(ValueError):
                self.summarize()
            self.record[key] = original
        self.record["outputs"][0]["type"] = "Trajectory"
        self.save()
        with self.assertRaises(ValueError):
            self.summarize()

    def test_requires_all_recorded_verification_phases_when_present(self):
        phases = ("before_validation", "after_validation", "before_execution", "after_execution", "before_completion")
        self.record["input_verification"] = {phase: "verified" for phase in phases}
        self.save()
        result = self.summarize()
        self.assertEqual(result["samples"], 4)
        self.assertEqual(result["run_provenance"]["input_verification"], self.record["input_verification"])
        for phase in phases:
            self.record["input_verification"][phase] = None
            self.save()
            with self.assertRaisesRegex(ValueError, "input verification"):
                self.summarize()
            self.record["input_verification"][phase] = "verified"

    def test_checks_canonical_input_bundle_and_its_metadata(self):
        executable = self.attempt / "gumol"
        executable.write_bytes(b"exe")
        self.record["executable"] = descriptor(executable)
        components = [
            {"role": "executable", "size": 3, "sha256": hashlib.sha256(b"exe").hexdigest()},
            {"role": "inputs/original.toml", "size": 5, "sha256": hashlib.sha256(b"input").hexdigest()},
            {"role": "inputs/simulation.toml", "size": 9, "sha256": hashlib.sha256(b"generated").hexdigest()},
        ]
        self.record["input_bundle"] = {
            "version": 1, "algorithm": "sha256",
            "sha256": "834c5a6996b74055ca56f6fb72d1732647e0b2d397fccef4a06cc11e6a89f098",
            "components": components,
        }
        self.save()
        self.assertEqual(self.summarize()["run_provenance"]["input_bundle"], self.record["input_bundle"])
        self.record["executable"]["sha256"] = "0" * 64
        self.save()
        with self.assertRaisesRegex(ValueError, "input bundle"):
            self.summarize()
        self.record["executable"] = descriptor(executable)
        self.record["input_bundle"]["version"] = 2
        self.save()
        with self.assertRaisesRegex(ValueError, "input bundle"):
            self.summarize()
        self.record["input_bundle"]["version"] = 1
        self.record["inputs"].append(dict(self.record["inputs"][0]))
        self.save()
        with self.assertRaisesRegex(ValueError, "duplicate input bundle"):
            self.summarize()

    def test_refuses_ambiguous_or_outside_outputs_and_duplicate_keys(self):
        self.record["outputs"].append(dict(self.record["outputs"][0]))
        self.save()
        with self.assertRaises(ValueError):
            self.summarize()
        self.record["outputs"].pop()
        self.record["outputs"][0]["path"] = str(self.input)
        self.save()
        with self.assertRaises(ValueError):
            summarize_record(self.record_path, "original.toml", 0, 2, 3)
        self.record_path.write_text('{"schema_version": 1, "schema_version": 1}')
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.summarize()


if __name__ == "__main__":
    unittest.main()
