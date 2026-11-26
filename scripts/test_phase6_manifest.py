import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from phase6_screen_manifest import assemble
from study_attempt import canonical, read, sha


class ManifestTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.output = self.root / "archive" / "manifest.json"
        self.output.parent.mkdir()
        self.cell = dict(protein="CXCR4", construct="E343D", temperature_K="310.15", replicate=2)
        self.top, self.coord, self.ids = [self.write(n, n) for n in ("top", "coordinates", "selection")]
        mapping = patch("phase6_screen.resolve", return_value={"topology_sha256": sha(self.top),
                        "selection_sha256": sha(self.ids)})
        mapping.start()
        self.addCleanup(mapping.stop)

    def write(self, name, value):
        path = self.root / name
        path.write_bytes(canonical(value))
        return path

    def records(self, synthetic=True):
        self.origin = self.write("origin.json", dict(cell=self.cell, accepted=True, model_start=41002,
            kind="phase6-synthetic-origin-v1" if synthetic else "phase6-equilibration-release-v1",
            topology_sha256=sha(self.top), coordinates_sha256=sha(self.coord)))
        self.pairs = []
        self.terminal = None
        for i in range(2):
            trr = self.write(f"frame-{i}", i)
            record = self.write(f"record-{i}", dict(cell=self.cell, equilibration_sha256=sha(self.origin),
                kind="phase6-synthetic-segment-v1" if synthetic else "phase6-screen-segment-v1", trr_sha256=sha(trr),
                previous_record_sha256=self.terminal, start=i * 5_000_000, end=(i + 1) * 5_000_000))
            self.pairs.append((record, trr))
            self.terminal = sha(record)

    def assemble(self, pin=None, start=None):
        return assemble(self.output, self.origin, pin or sha(self.origin), self.terminal, self.top, self.coord,
                        self.ids, self.pairs, start)

    def test_manifest_paths_pins_and_evidence_classes(self):
        for synthetic, kind in ((True, "phase6-screen-rehearsal-v1"), (False, "phase6-post-equilibration-screen-v1")):
            with self.subTest(kind=kind):
                self.records(synthetic)
                receipt = self.assemble()
                manifest = read(self.output)
                self.assertEqual(receipt["sha256"], sha(self.output))
                self.assertEqual(receipt["kind"], kind)
                self.assertEqual(manifest["model_start"], 41002)
                self.assertEqual(manifest["segments"][-1]["record"]["sha256"], self.terminal)
                for segment in manifest["segments"]:
                    for ref in segment.values():
                        self.assertEqual(sha(self.output.parent / ref["path"]), ref["sha256"])
                with self.assertRaisesRegex(ValueError, "already exists"):
                    self.assemble()
                self.assertEqual(receipt["sha256"], sha(self.output))
                self.output = self.output.with_name("screen.json")

    def test_publication_requires_correct_origin_terminal_and_trajectory(self):
        self.records()
        with self.assertRaisesRegex(ValueError, "equilibration record digest"):
            self.assemble(pin="0" * 64)
        with self.assertRaisesRegex(ValueError, "equilibration record does not release"):
            self.assemble(start=41001)
        self.terminal = "0" * 64
        with self.assertRaisesRegex(ValueError, "terminal record digest"):
            self.assemble()
        self.terminal = sha(self.pairs[-1][0])
        self.pairs[0][1].write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "trajectory digest"):
            self.assemble()
        self.assertFalse(self.output.exists())

    def test_mixed_kind_reordered_chain_and_incomplete_endpoint(self):
        self.records()
        self.pairs.reverse()
        with self.assertRaisesRegex(ValueError, "lineage"):
            self.assemble()
        self.pairs.reverse()
        self.pairs.pop()
        self.terminal = sha(self.pairs[0][0])
        with self.assertRaisesRegex(ValueError, "incomplete"):
            self.assemble()
        record = self.pairs[0][0]
        for kind in ("phase6-screen-segment-v1", "phase6-engineering-backbone-rmsd"):
            record.write_bytes(canonical(dict(read(record), kind=kind)))
            self.terminal = sha(record)
            with self.assertRaisesRegex(ValueError, "lineage"):
                self.assemble()
        self.assertFalse(self.output.exists())
