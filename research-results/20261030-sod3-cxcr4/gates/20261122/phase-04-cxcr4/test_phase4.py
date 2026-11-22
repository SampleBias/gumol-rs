import gzip
import hashlib
import json
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

from audit_models import audit, audit_scaffold
from build_scaffold import HERE, read_deposition


class Phase4Tests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def cli(self, script, dest):
        return subprocess.run([sys.executable, "-B", str(HERE / script), str(dest)], capture_output=True)

    def test_replay_matches_packaged_coordinates_and_audit(self):
        scaffold, models = self.root / "scaffold", self.root / "models"
        for script, dest in [("build_scaffold.py", scaffold), ("build_termini.py", models)]:
            proc = self.cli(script, dest)
            self.assertEqual(proc.returncode, 0, proc.stderr)
        for path in scaffold.iterdir():
            self.assertEqual(path.read_bytes(), (HERE / "scaffold" / path.name).read_bytes())
        self.assertEqual((models / "terminal-manifest.json").read_bytes(), (HERE / "terminal-manifest.json").read_bytes())
        with tarfile.open(HERE / "terminal-models.tar.xz") as tar:
            files = [m for m in tar.getmembers() if m.isfile()]
            self.assertEqual(sorted(Path(m.name).name for m in files), sorted(p.name for p in models.iterdir()))
            for member in files:
                self.assertEqual(tar.extractfile(member).read(), (models / Path(member.name).name).read_bytes())
        self.assertEqual(audit(models, scaffold), json.loads((HERE / "coordinate-audit.json").read_text()))

    def test_corrupt_source_rejected_before_parse(self):
        raw = gzip.decompress((HERE / "sources/8k3z.cif.gz").read_bytes())
        (self.root / "8k3z.cif.gz").write_bytes(gzip.compress(raw.replace(b"8K3Z", b"8K4Z", 1)))
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            read_deposition(self.root)

    def assert_bad_deposition_row(self, original, replacement, message):
        out = self.root / "scaffold"
        shutil.copytree(HERE / "scaffold", out, dirs_exist_ok=True)
        table = out / "deposition-map.tsv"
        data = table.read_text()
        self.assertIn(original, data)
        table.write_text(data.replace(original, replacement, 1))
        path = out / "manifest.json"
        manifest = json.loads(path.read_text())
        manifest["artifacts_sha256"][table.name] = hashlib.sha256(table.read_bytes()).hexdigest()
        path.write_text(json.dumps(manifest))
        with self.assertRaisesRegex(ValueError, message):
            audit_scaffold(out)

    def test_ligand_numbering_checked_even_when_hash_is_updated(self):
        self.assert_bad_deposition_row("D\t1\tD\t1\tP48061\t22\t", "D\t1\tD\t1\tP48061\t1\t", "partner numbering")

    def test_unobserved_partner_sequence_and_accession_checked(self):
        row = "C\t59\tC\t59\tP63096\t59\tA\t0"
        for replacement, error in [(row.replace("P63096", "WRONG"), "accession"),
                                   (row.replace("\tA\t0", "\tW\t0"), "sequence identity"),
                                   (row.replace("C\t59\tP63096", "C\t69\tP63096"), "numbering")]:
            with self.subTest(replacement=replacement):
                self.assert_bad_deposition_row(row, replacement, error)

    def test_reported_partner_atom_inventory_checked(self):
        row = "A\t25\tA\t1\tP61073\t25\tK\t9\t"
        for bad in [row.replace("K\t9", "K\t8"), row + "NZ"]:
            with self.subTest(row=bad):
                self.assert_bad_deposition_row(row, bad, "atom coverage")

    def test_parent_manifest_is_bound_to_scaffold(self):
        manifest = json.loads((HERE / "terminal-manifest.json").read_text())
        manifest["scaffold_sha256"] = "0" * 64
        (self.root / "terminal-manifest.json").write_text(json.dumps(manifest))
        with self.assertRaisesRegex(ValueError, "different scaffold"):
            audit(self.root, HERE / "scaffold")

    def test_nonfinite_coordinate_rejected_before_error_reduction(self):
        out = self.root / "scaffold"
        shutil.copytree(HERE / "scaffold", out)
        pdb = out / "observed-complex.pdb"
        lines = pdb.read_text().splitlines()
        i = next(i for i, line in enumerate(lines) if line.startswith("ATOM")) + 3
        lines[i] = lines[i][:30] + "     nan" + lines[i][38:]
        pdb.write_text("\n".join(lines) + "\n")
        path = out / "manifest.json"
        manifest = json.loads(path.read_text())
        manifest["artifacts_sha256"][pdb.name] = hashlib.sha256(pdb.read_bytes()).hexdigest()
        path.write_text(json.dumps(manifest))
        with self.assertRaisesRegex(ValueError, "non-finite atomic coordinate"):
            audit_scaffold(out)

    def test_existing_outputs_preserved(self):
        marker = self.root / "existing"
        marker.write_text("keep")
        for script in ("build_scaffold.py", "build_termini.py", "build_gi_domain.py"):
            proc = self.cli(script, self.root)
            self.assertEqual(proc.returncode, 2)
            self.assertEqual(marker.read_text(), "keep")
            self.assertEqual(list(self.root.iterdir()), [marker])


if __name__ == "__main__":
    unittest.main()
