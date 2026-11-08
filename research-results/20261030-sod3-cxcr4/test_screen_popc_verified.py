import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from screen_popc_verified import assemble


def make_case(base):
    manifest = {"schema_version": 1, "temperature_k": 303.15, "leaflet_lipid_counts": [64, 64], "replicas": []}
    for i in range(5):
        char = str(i + 1)
        source = {"run_id": f"run-{i}", "attempt_id": "1", "record_sha256": char * 64,
                  "record_digest_matched": True, "analysis_record_sha256": chr(97+i) * 64,
                  "analysis_record_digest_matched": True, "capture_sha256": chr(48+i) * 64,
                  "trajectory_sha256": chr(98+i) * 64}
        frames = [{"step": step, "time_ps": step * 100., "a_angstrom": [64., 0., 0.], "b_angstrom": [0., 64., 0.]}
                  for step in (1, 251, 501)]
        export = {"schema_version": 1, "operation": "verified-cell-series", "status": "ok",
                  "detail": {"kind": "verified-fixed-cell-series", "version": 1,
                             "verification": "file-integrity-and-component-consistency-only", "source": source,
                             "time_source": "verified-fixed-step-schedule", "cell_units": "angstrom",
                             "cell_mode": "fixed-orthorhombic", "frame_count": 3, "frames": frames}}
        raw = json.dumps(export).encode()
        path = base / f"replica-{i}.json"
        path.write_bytes(raw)
        manifest["replicas"].append({"id": f"replica-{i}", "seed": i+1, "equilibration_end_ps": 100.,
                                     "cell_export": path.name, "cell_export_sha256": hashlib.sha256(raw).hexdigest()})
    return manifest


def rewrite(base, entry, mutate):
    path = base / entry["cell_export"]
    value = json.loads(path.read_bytes())
    mutate(value)
    raw = json.dumps(value).encode()
    path.write_bytes(raw)
    entry["cell_export_sha256"] = hashlib.sha256(raw).hexdigest()


def make_variable(base):
    manifest = make_case(base)
    def convert(data):
        data["schema_version"] = 2
        data["operation"] = "verified-variable-cell-series"
        detail = data["detail"]
        detail["kind"] = "verified-variable-cell-series"
        detail["version"] = 2
        detail["cell_mode"] = "variable-orthorhombic"
        detail["source"]["cell_trace_policy"] = "capture-per-frame-binary64-v1"
        detail["source"]["execution_profile"] = {
            "version": 1, "algorithm": "experimental-synchronized-position-impulse-v1",
            "constraint_policy": "hydrogen-bonds", "thermostat": "seeded-csvr",
            "pressure_tau_fs": 1300.0, "compressibility_per_bar": 0.003,
            "lateral_pressure_bar": 110.0, "normal_pressure_bar": 90.0,
            "validated_for_production": False,
        }
        for i, frame in enumerate(detail["frames"]):
            frame["a_angstrom"][0] += 0.05 * i
    for entry in manifest["replicas"]:
        rewrite(base, entry, convert)
    return manifest


class VerifiedPopcAdapterChecks(unittest.TestCase):
    def test_synthetic_variable_cell_data_reach_numeric_screen(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            report = assemble(make_variable(base), base)
            self.assertEqual(report["schema_version"], 2)
            self.assertEqual(report["numeric_screen"], "passed")
            self.assertEqual(report["study_gate"], "not evaluated")
            self.assertEqual(report["cell_mode"], "variable-orthorhombic")
            self.assertAlmostEqual(report["mean_area_angstrom2"], 64.05)
            self.assertIn("do not validate", report["limitations"])

    def test_variable_schema_provenance_and_mixed_modes_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            manifest = make_variable(base)
            rewrite(base, manifest["replicas"][0], lambda x: x["detail"]["source"]["execution_profile"].__setitem__("validated_for_production", 0))
            with self.assertRaisesRegex(ValueError, "provenance"):
                assemble(manifest, base)
            manifest = make_variable(base)
            rewrite(base, manifest["replicas"][0], lambda x: x["detail"]["source"].__setitem__("cell_trace_policy", "unverified"))
            with self.assertRaisesRegex(ValueError, "provenance"):
                assemble(manifest, base)
            manifest = make_variable(base)
            fixed_path = base / "fixed.json"
            # Replace one v2 export with a valid v1 export and retain its pin.
            fixed_base = base / "fixed"
            fixed_base.mkdir()
            fixed = make_case(fixed_base)["replicas"][0]
            fixed_path.write_bytes((fixed_base / fixed["cell_export"]).read_bytes())
            manifest["replicas"][1]["cell_export"] = fixed_path.name
            manifest["replicas"][1]["cell_export_sha256"] = hashlib.sha256(fixed_path.read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError, "cannot be mixed"):
                assemble(manifest, base)

    def test_variable_exports_reject_bad_pins_geometry_and_short_duration(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            manifest = make_variable(base)
            rewrite(base, manifest["replicas"][0], lambda x: x["detail"]["source"].__setitem__("analysis_record_digest_matched", False))
            with self.assertRaises(ValueError):
                assemble(manifest, base)
            manifest = make_variable(base)
            rewrite(base, manifest["replicas"][0], lambda x: x["detail"]["frames"][1]["a_angstrom"].__setitem__(0, float('nan')))
            with self.assertRaises(ValueError):
                assemble(manifest, base)
            manifest = make_variable(base)
            rewrite(base, manifest["replicas"][0], lambda x: x["detail"]["frames"][1].__setitem__("time_ps", 25099.))
            with self.assertRaises(ValueError):
                assemble(manifest, base)
            manifest = make_variable(base)
            def short(data):
                data["detail"]["frames"] = data["detail"]["frames"][:2]
                data["detail"]["frame_count"] = 2
            rewrite(base, manifest["replicas"][0], short)
            with self.assertRaisesRegex(ValueError, "50 ns"):
                assemble(manifest, base)

    def test_synthetic_exports_are_screened_but_not_authenticated(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            report = assemble(make_case(base), base)
            self.assertEqual(report["schema_version"], 1)
            self.assertEqual(report["numeric_screen"], "passed")
            self.assertEqual(report["study_gate"], "not evaluated")
            self.assertEqual(len(report["cell_exports"]), 5)
            self.assertIn("not authenticated", report["export_authentication"])

    def test_rejects_changed_bytes_and_duplicate_sources(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            manifest = make_case(base)
            (base / manifest["replicas"][0]["cell_export"]).write_bytes(b"corrupted")
            with self.assertRaises(ValueError):
                assemble(manifest, base)
            manifest = make_case(base)
            other = manifest["replicas"][0]
            replica = manifest["replicas"][1]
            replica["cell_export"], replica["cell_export_sha256"] = other["cell_export"], other["cell_export_sha256"]
            with self.assertRaisesRegex(ValueError, "duplicate"):
                assemble(manifest, base)

    def test_rejects_unpinned_changed_cell_and_short_duration(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            manifest = make_case(base)
            rewrite(base, manifest["replicas"][0], lambda x: x["detail"]["source"].__setitem__("record_digest_matched", False))
            with self.assertRaises(ValueError):
                assemble(manifest, base)
            manifest = make_case(base)
            rewrite(base, manifest["replicas"][0], lambda x: x["detail"]["frames"][1]["a_angstrom"].__setitem__(0, 65.))
            with self.assertRaises(ValueError):
                assemble(manifest, base)
            manifest = make_case(base)
            def short(x):
                x["detail"]["frames"] = x["detail"]["frames"][:2]
                x["detail"]["frame_count"] = 2
            rewrite(base, manifest["replicas"][0], short)
            with self.assertRaisesRegex(ValueError, "50 ns"):
                assemble(manifest, base)

    def test_rejects_changed_schedule_and_schema(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            manifest = make_case(base)
            rewrite(base, manifest["replicas"][0], lambda x: x["detail"]["frames"][1].__setitem__("time_ps", 25099.))
            with self.assertRaises(ValueError):
                assemble(manifest, base)
            manifest = make_case(base)
            rewrite(base, manifest["replicas"][0], lambda x: x["detail"].__setitem__("cell_mode", "variable"))
            with self.assertRaises(ValueError):
                assemble(manifest, base)

    def test_preserves_tiny_cell_components_and_rejects_shear(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            manifest = make_case(base)
            def tiny(x):
                for frame in x["detail"]["frames"]:
                    frame["a_angstrom"][1] = 1e-11
            rewrite(base, manifest["replicas"][0], tiny)
            self.assertEqual(assemble(manifest, base)["numeric_screen"], "passed")
            def shear(x):
                x["detail"]["frames"][1]["a_angstrom"][1] = 1e-6
            rewrite(base, manifest["replicas"][0], shear)
            with self.assertRaises(ValueError):
                assemble(manifest, base)

    def test_rejects_duplicate_json_keys(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            manifest = make_case(base)
            entry = manifest["replicas"][0]
            path = base / entry["cell_export"]
            raw = path.read_text().replace('"status": "ok"', '"status": "error", "status": "ok"').encode()
            path.write_bytes(raw)
            entry["cell_export_sha256"] = hashlib.sha256(raw).hexdigest()
            with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
                assemble(manifest, base)


if __name__ == "__main__":
    unittest.main()
