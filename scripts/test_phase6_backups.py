import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from phase6_core import REPAIRS, analyze, prepared_model
from phase6_sites import archive_model, reader_options, resolve
from study_attempt import bound_origin, canonical, digest, read, sha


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

    def test_release_bound_readback_uses_archived_sod3_selection_and_anchors(self):
        spec = self.spec("SOD3_reference")
        spec.update(temperature_k=310.15, replicate_seed=1)
        spec["inputs"]["coordinates"]["sha256"] = "a" * 64
        record = {"kind": "phase6-equilibration-release-v1", "accepted": True,
                  "cell": {"protein": "SOD3", "construct": "reference", "temperature_K": "310.15", "replicate": 1},
                  "coordinates_sha256": "a" * 64, "topology_sha256": spec["inputs"]["topology"]["sha256"]}
        raw = canonical(record)
        pin = digest(raw)
        self.spec_path.write_bytes(canonical(spec))
        with self.assertRaisesRegex(ValueError, "independently supplied origin pin"):
            prepared_model(self.spec_path, spec, None, False, pin)
        spec["origin"] = {"record": raw.decode(), "sha256": pin}
        self.spec_path.write_bytes(canonical(spec))
        model, mapping, atoms = prepared_model(self.spec_path, spec, None, True, pin)
        self.assertEqual((model["origin_sha256"], model["origin_cell"], atoms), (pin, record["cell"], 2624))
        self.assertTrue(mapping["anchors"])
        with self.assertRaisesRegex(ValueError, "independently supplied origin pin"):
            prepared_model(self.spec_path, spec, None, False)
        with self.assertRaisesRegex(ValueError, "origin cell differs"):
            bound_origin(dict(spec, replicate_seed=2))
        with self.assertRaisesRegex(ValueError, "origin cell differs"):
            bound_origin(dict(spec, temperature_k=330.0))
        changed = canonical(dict(record, accepted=False))
        with self.assertRaisesRegex(ValueError, "origin record digest"):
            bound_origin(dict(spec, origin={"record": changed.decode(), "sha256": pin}))
        with self.assertRaisesRegex(ValueError, "accepted origin"):
            bound_origin(dict(spec, origin={"record": changed.decode(), "sha256": digest(changed)}))
        spec["inputs"]["selections"]["sha256"] = "b" * 64
        with self.assertRaisesRegex(ValueError, "selection differs from mapping"):
            prepared_model(self.spec_path, spec, None, True, pin)

    def test_bound_cxcr4_release_requires_its_coordinate_start(self):
        mapping = resolve("CXCR4_reference", 41001)
        spec = {"protein": "CXCR4_reference", "ensemble": "nvt", "temperature_k": 330.0, "replicate_seed": 1,
                "inputs": {"topology": {"sha256": mapping["topology_sha256"]}, "coordinates": {"sha256": "a" * 64},
                           "selections": {"sha256": mapping["selection_sha256"]}}}
        record = {"kind": "phase6-equilibration-release-v1", "accepted": True,
                  "cell": {"protein": "CXCR4", "construct": "reference", "temperature_K": "330.00", "replicate": 1},
                  "coordinates_sha256": "a" * 64, "topology_sha256": mapping["topology_sha256"]}
        for start in (None, 41001):
            if start is not None:
                record["model_start"] = start
            raw = canonical(record)
            pin = digest(raw)
            spec["origin"] = {"record": raw.decode(), "sha256": pin}
            self.spec_path.write_bytes(canonical(spec))
            if start is None:
                with self.assertRaisesRegex(ValueError, "model start differs from family"):
                    prepared_model(self.spec_path, spec, 41001, False, pin)
            else:
                with self.assertRaisesRegex(ValueError, "origin model start differs"):
                    prepared_model(self.spec_path, spec, 41002, False, pin)
                model, _, atoms = prepared_model(self.spec_path, spec, None, False, pin)
                self.assertEqual((model["model_start"], atoms), (41001, 592))
