import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from phase6_design import CELL_FIELDS, LEGACY, MANUSCRIPT, MANUSCRIPT_PIN, MATRIX_PIN, check_assignment, screen_rows
from phase6_report import report
from phase6_screen import check_origin, read_screen
from study_attempt import canonical, sha

ROOT = Path(__file__).resolve().parents[1]


class ManuscriptReportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cmd = [sys.executable, "-B", ROOT/"docs/study-readiness/check_manuscript_amendment.py", "emit-synthetic"]
        cls.fixture = subprocess.check_output(cmd)

    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.path = Path(work.name)/"index.json"
        self.data = json.loads(self.fixture)

    def run_report(self, design=MANUSCRIPT):
        self.path.write_bytes(canonical(self.data))
        return report(self.path, sha(self.path), design)

    def test_complete_figure_table_and_archived_arithmetic(self):
        result = self.run_report()
        self.assertEqual(len(result["replicas"]), 40)
        self.assertEqual(len(screen_rows(LEGACY)), 80)
        self.assertEqual(result["joint_decision"]["status"], "assessable")
        first, second = result["contrasts"]
        self.assertAlmostEqual(first["effect_angstrom"], -.4)
        self.assertAlmostEqual(second["effect_angstrom"], 0.)
        self.assertAlmostEqual(first["degrees_of_freedom"], 16.)
        self.assertAlmostEqual(first["standard_error_angstrom"], .005**.5)
        self.assertAlmostEqual(first["p_holm"], 0.00007141788792131347, places=12)
        self.assertEqual(second["p_holm"], 1.)
        self.assertTrue(first["directional_support"])
        self.assertFalse(second["directional_support"])
        dots, estimates = [p["data"]["values"] for p in result["interval_figure"]["vconcat"]]
        self.assertEqual([d["mean"] for d in dots], [r["mean_angstrom"] for r in result["replicas"]])
        for row, point in zip(result["contrasts"], estimates, strict=True):
            self.assertEqual(row["effect_angstrom"], point["effect"])
            self.assertEqual(row["pointwise_95_angstrom"], [point["low"], point["high"]])
            self.assertEqual(row["input_sha256"], point["input_sha256"])
        self.assertIn("Synthetic", result["interval_figure"]["title"]["text"])

    def test_missing_and_failed_qualification_withhold_joint_test(self):
        for change in ("missing", "sampling"):
            with self.subTest(change=change):
                self.data = json.loads(self.fixture)
                if change == "missing":
                    self.data["replicas"].pop()
                else:
                    self.data["replicas"][-1]["gates"]["sampling"] = False
                result = self.run_report()
                self.assertEqual(result["joint_decision"], dict(status="withheld", unassessable_families=["CXCR4"]))
                usable, affected = result["contrasts"]
                self.assertEqual(usable["status"], "assessable")
                self.assertIn("absent" if change == "missing" else "sampling", affected["reason"])
                self.assertTrue(all(c["p_holm"] is None and c["directional_support"] is None for c in (usable, affected)))
                self.assertEqual(len(result["replicas"]), 40)

    def test_matrix_seeds_and_duplicate_identity(self):
        with self.assertRaisesRegex(ValueError, "matrix"):
            self.run_report(LEGACY)
        self.data["matrix_sha256"] = MATRIX_PIN
        with self.assertRaisesRegex(ValueError, "matrix"):
            self.run_report()
        self.data["matrix_sha256"] = MANUSCRIPT_PIN
        self.data["replicas"][0]["velocity_seed"] += 1
        with self.assertRaisesRegex(ValueError, "random stream"):
            self.run_report()
        self.data["replicas"][0]["velocity_seed"] -= 1
        self.data["replicas"].append(self.data["replicas"][0])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.run_report()

    def test_reader_and_origin_reject_cross_design_or_stream(self):
        row = self.data["replicas"][0]
        cell = {k: row[k] for k in CELL_FIELDS}
        manifest = dict(kind="phase6-screen-rehearsal-v1", ensemble="fixed-cell-nvt", timestep_fs=2, frame_every=5000,
                        cell=cell, matrix_sha256=MANUSCRIPT_PIN, velocity_seed=row["velocity_seed"], thermostat_seed=row["thermostat_seed"])
        check_assignment(manifest, cell, MANUSCRIPT)
        self.path.write_bytes(canonical(manifest))
        with self.assertRaisesRegex(ValueError, "protocol"):
            read_screen(self.path, sha(self.path), self.path, design=LEGACY)
        manifest["thermostat_seed"] += 1
        self.path.write_bytes(canonical(manifest))
        with self.assertRaisesRegex(ValueError, "random stream"):
            read_screen(self.path, sha(self.path), self.path, design=MANUSCRIPT)
        with self.assertRaisesRegex(ValueError, "random stream"):
            check_origin(manifest, manifest, True, MANUSCRIPT)

    def test_measured_report_checks_both_pins_and_seed_before_using_values(self):
        base = self.path.parent
        row = self.data["replicas"][0]
        cell = {k: row[k] for k in CELL_FIELDS}
        def write(name, obj):
            path = base/name
            path.write_bytes(canonical(obj))
            return dict(path=name, sha256=sha(path))
        from phase6_sites import PROTOCOL
        manifest = dict(kind="phase6-screen-rehearsal-v1", cell=cell, matrix_sha256=MANUSCRIPT_PIN,
                        velocity_seed=row["velocity_seed"], thermostat_seed=row["thermostat_seed"])
        for origin_pin, measurement_pin, delta, expected in (
            (MATRIX_PIN, MANUSCRIPT_PIN, 0, "matrix"),
            (MANUSCRIPT_PIN, MATRIX_PIN, 0, "matrix"),
            (MANUSCRIPT_PIN, MANUSCRIPT_PIN, 1, "random stream"),
        ):
            with self.subTest(expected=expected, measurement_pin=measurement_pin):
                m = dict(manifest, matrix_sha256=origin_pin, velocity_seed=row["velocity_seed"]+delta)
                entry = write("manifest", m)
                measured = dict(kind="phase6-measured-rehearsal-v1", cell=cell, protocol_sha256=sha(PROTOCOL),
                                matrix_sha256=measurement_pin, source=m, manifest_sha256=entry["sha256"])
                item = dict(cell=cell, state="complete", manifest=entry, measurement=write("measurement", measured))
                self.data = dict(kind="phase6-rehearsal-index-v1", matrix_sha256=MANUSCRIPT_PIN, replicas=[item])
                with self.assertRaisesRegex(ValueError, expected):
                    self.run_report()
        self.data["kind"] = "phase6-screen-index-v1"
        with self.assertRaisesRegex(ValueError, "measurement origin"):
            self.run_report()
