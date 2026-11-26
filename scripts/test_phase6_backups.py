import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from phase6_core import REPAIRS, analyze, prepared_model
from phase6_sites import archive_model, reader_options, resolve
from study_attempt import canonical, read, sha


class BackupModelTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.spec_path = self.root / "spec.json"

    def spec(self, protein):
        label = archive_model(protein)
        mapping = resolve(label)
        repair = read(REPAIRS / (label + ".json"))
        return {"protein": protein, "ensemble": "nvt", "inputs": {
            "topology": {"sha256": repair["topology_sha256"]},
            "coordinates": {"sha256": repair["conditioned_sha256"]},
            "selections": {"sha256": mapping["selection_sha256"]}}}

    def prepare(self, spec, start=None, secondary=False):
        self.spec_path.write_bytes(canonical(spec))
        return prepared_model(self.spec_path, spec, start, secondary)

    def test_conditioned_inputs_and_reader_options_for_every_construct(self):
        for protein in ("SOD3_reference", "SOD3_C195S", "SOD3_R213G", "SOD3_N180A_R186A"):
            with self.subTest(protein=protein):
                model, mapping, atoms = self.prepare(self.spec(protein))
                self.assertEqual(atoms, 2624)
                self.assertEqual(model["spec_sha256"], sha(self.spec_path))
                self.assertEqual(model["disulfide_record_sha256"], sha(REPAIRS / (mapping["model"] + ".json")))
                primary = reader_options(self.root, mapping, secondary=False)
                self.assertEqual(primary, ["--sod3-anchors", self.root / "anchors.json"])
                self.assertEqual(read(primary[1]), mapping["anchors"])
                both = reader_options(self.root, mapping, secondary=True)
                self.assertEqual(both[:2], primary)
                self.assertEqual(both[2], "--secondary")
                self.assertEqual(read(both[3]), mapping["sites"])

    def test_original_coordinates_and_mixed_input_roles_are_rejected(self):
        ref = self.spec("SOD3_reference")
        repair = read(REPAIRS / "SOD3_reference.json")
        ref["inputs"]["coordinates"]["sha256"] = repair["initial_sha256"]
        with self.assertRaisesRegex(ValueError, "conditioned SOD3"):
            self.prepare(ref)
        other = self.spec("SOD3_N180A_R186A")
        for role in other["inputs"]:
            with self.subTest(role=role), self.assertRaisesRegex(ValueError, "conditioned SOD3"):
                ref = self.spec("SOD3_reference")
                ref["inputs"][role] = other["inputs"][role]
                self.prepare(ref)

    def test_start_and_ensemble_match_family(self):
        spec = self.spec("SOD3_reference")
        with self.assertRaisesRegex(ValueError, "model or start"):
            self.prepare(spec, start=41001)
        spec["ensemble"] = "npt"
        with self.assertRaisesRegex(ValueError, "fixed-cell"):
            self.prepare(spec)
        with self.assertRaisesRegex(ValueError, "model-start"):
            self.prepare({"ensemble": "nvt", "protein": "CXCR4_reference"})

    def test_incomplete_chain_stops_before_model_dispatch(self):
        with patch("phase6_core.verify_backup", return_value={"run_complete": False}), \
                self.assertRaisesRegex(ValueError, "complete Phase 5 chain"):
            analyze(self.root, "0" * 64, None, self.root, self.root)
