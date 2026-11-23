import io
import json
import os
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

from openmm import app

from audit_mature_complexes import NEW, audit
from audit_models import positions
from build_mature_complexes import HERE, targets
from test_partner_atoms import from_archive


class MatureComplexTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = "CXCR4_reference-41001"
        cls.model = from_archive("mature", cls.reference)
        cls.parent = from_archive("partner-atoms", cls.reference)
        cls.sequence = targets("reference")

    def test_archive_and_manifest_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/"models"
            subprocess.run([sys.executable, "-B", str(HERE/"build_mature_complexes.py"), str(out)], check=True,
                           env={**os.environ, "OPENBLAS_NUM_THREADS": "1"})
            manifest = out/"mature-manifest.json"
            self.assertEqual(manifest.read_bytes(), (HERE/"mature"/manifest.name).read_bytes())
            labels = json.loads(manifest.read_bytes())["models"]
            self.assertEqual(len(labels), 8)
            with tarfile.open(HERE/"mature/complexes.tar.xz") as archive:
                self.assertCountEqual(archive.getnames(), [x+".pdb" for x in labels])
                for label in labels:
                    self.assertEqual(archive.extractfile(label+".pdb").read(), (out/(label+".pdb")).read_bytes())

    def test_common_terminal_coordinates_across_constructs_and_starts(self):
        def new_coords(text):
            coords = positions(app.PDBFile(io.StringIO(text)))
            return {k: tuple(p) for k,p in coords.items() if k[1] in NEW[k[0]] or k == ("G",63,"O")}
        expected = new_coords(self.model)
        with tarfile.open(HERE/"mature/complexes.tar.xz") as archive:
            for f in archive:
                self.assertEqual(new_coords(archive.extractfile(f).read().decode()), expected)

    def test_rejects_missing_mature_ser2(self):
        wrong = "\n".join(s for s in self.model.splitlines() if not s.startswith("ATOM") or s[21:26] != "B   2")
        with self.assertRaisesRegex(ValueError, "chain endpoints"):
            audit(wrong, self.parent, self.sequence)

    def test_g63_oxygen_cannot_leave_the_carbonyl(self):
        wrong = "\n".join(s[:30]+"  30.000"+s[38:] if s.startswith("ATOM") and s[21:26] == "G  63"
                         and s[12:16].strip() == "O" else s for s in self.model.splitlines())
        with self.assertRaisesRegex(ValueError, "G63 carbonyl rotation"):
            audit(wrong, self.parent, self.sequence)

    def test_wrong_construct_cannot_use_reference_mapping(self):
        with self.assertRaisesRegex(ValueError, "identity at A343"):
            audit(self.model, self.parent, targets("E343D"))


if __name__ == "__main__":
    unittest.main()
