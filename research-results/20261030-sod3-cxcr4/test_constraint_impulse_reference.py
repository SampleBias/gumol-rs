"""Check locked independent impulse references and embedded test copies."""
import hashlib
import json
from pathlib import Path
import unittest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GATE = HERE / "gates/20261107/phase-02-engine"
COPY = ROOT / "gumol-sim/data/constraint_impulses"


class ConstraintImpulseReferenceTests(unittest.TestCase):
    def test_reference_pins_and_embedded_fixture_copies(self):
        for suffix in ("", "-force"):
            fixture = f"constraint-impulse{suffix}-fixture.json"
            reference = f"constraint-impulse{suffix}-reference.json"
            with self.subTest(suffix=suffix):
                for name in (fixture, reference):
                    self.assertEqual((GATE / name).read_bytes(), (COPY / name).read_bytes())
                data = json.loads((GATE / reference).read_text())
                self.assertEqual(data["schema_version"], 1)
                for path, expected in data["input_sha256"].items():
                    self.assertEqual(hashlib.sha256((HERE / path).read_bytes()).hexdigest(), expected, path)

    def test_reused_settle_reference_pins(self):
        data = json.loads((GATE / "constraint-impulse-settle-reference.json").read_text())
        self.assertEqual(data["schema_version"], 1)
        for path, expected in data["input_sha256"].items():
            self.assertEqual(hashlib.sha256((HERE / path).read_bytes()).hexdigest(), expected, path)


if __name__ == "__main__":
    unittest.main()
