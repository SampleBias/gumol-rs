import io
import json
import os
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

import numpy as np
from openmm import app

from audit_models import positions
from audit_partner_atoms import audit, coverage, explicit_disulfides, measure
from build_partner_atoms import HERE, REFERENCE, panel, repaired_sites


def from_archive(directory, name):
    with tarfile.open(HERE / directory / "complexes.tar.xz") as archive:
        return archive.extractfile(name+".pdb").read().decode("ascii")


class PartnerAtomTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.parent = from_archive("gi-domain", REFERENCE)
        cls.model = from_archive("partner-atoms", REFERENCE)
        cls.pdb = app.PDBFile(io.StringIO(cls.model))
        cls.coords = positions(cls.pdb)
        cls.names = {(r.chain.id, int(r.id)): r.name for r in cls.pdb.topology.residues()}
        cls.deposited = positions(app.PDBFile(str(HERE / "scaffold/observed-complex.pdb")))
        cls.sequence = panel(HERE / "sources")["reference"]
        cls.added = {(*site, a) for site, atoms in repaired_sites().items() for a in atoms}

    def test_all_eight_artifacts_rebuild_byte_for_byte(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "models"
            cmd = [sys.executable, "-B", str(HERE / "build_partner_atoms.py"), str(output)]
            subprocess.run(cmd, env={**os.environ, "OPENBLAS_NUM_THREADS": "1"}, check=True)
            manifest = output / "partner-manifest.json"
            self.assertEqual(manifest.read_bytes(), (HERE / "partner-atoms" / manifest.name).read_bytes())
            labels = json.loads(manifest.read_bytes())["models"]
            with tarfile.open(HERE / "partner-atoms/complexes.tar.xz") as archive:
                self.assertCountEqual(archive.getnames(), [label+".pdb" for label in labels])
                self.assertEqual(len(labels), 8)
                for label in labels:
                    self.assertEqual(archive.extractfile(label+".pdb").read(), (output / (label+".pdb")).read_bytes())
            again = subprocess.run(cmd, capture_output=True)
            self.assertNotEqual(again.returncode, 0)
            self.assertIn(b"already exists", again.stderr)

    def test_processed_chains_and_isoform_numbering(self):
        report = coverage(self.pdb, self.sequence, self.deposited)
        self.assertEqual(report["D"]["reference"], "P48061-2")
        self.assertEqual(report["D"]["absent_in_target_range"], [[63, 68]])
        self.assertEqual(report["G"]["absent_in_target_range"], [[2, 8], [64, 68]])
        self.assertEqual(report["B"]["absent_in_target_range"], [[2, 2]])
        self.assertEqual(report["C"]["retained_outside_target_range"], [[1, 1]])
        self.assertEqual(report["C"]["fully_modeled_residue_ranges"], [[59, 179]])

    def test_false_cap_or_lost_true_terminal_oxygen_is_rejected(self):
        oxygen = next(s for s in self.model.splitlines() if s[12:16].strip() == "OXT" and s[21:26] == "C 354")
        fake = self.model.replace("TER\nCONECT", oxygen[:6]+" 9999"+oxygen[11:17]+"GLU G  63"+oxygen[26:]+"\nTER\nCONECT")
        for model, position in [(fake, "G63"), (self.model.replace(oxygen+"\n", ""), "C354")]:
            with self.assertRaisesRegex(ValueError, "heavy-atom inventory at "+position):
                coverage(app.PDBFile(io.StringIO(model)), self.sequence, self.deposited)

    def test_coordinate_and_bond_provenance(self):
        line = next(s for s in self.model.splitlines() if s.startswith("ATOM"))
        tampered = self.model.replace(line, line[:30]+f"{float(line[30:38])+0.01:8.3f}"+line[38:])
        with self.assertRaisesRegex(ValueError, "parent coordinate changed"):
            audit(self.parent, tampered, self.added, self.sequence, self.deposited)
        link = next(s for s in self.model.splitlines() if s.startswith("CONECT"))
        with self.assertRaisesRegex(ValueError, "explicit disulfides changed"):
            explicit_disulfides(self.model.replace(link+"\n", ""))

    def test_new_contact_with_a_different_tail_conformation(self):
        point = self.coords["C", 193, "OD1"]
        overlap = self.coords | {("A", 330, "CB"): point + np.array([1.0, 0, 0])}
        with self.assertRaisesRegex(ValueError, "repaired atom contact"):
            measure(overlap, self.added, self.names)

    def test_bad_carbonyl_geometry_in_a_complete_inventory(self):
        key = ("C", 354, "O")
        shifted = self.coords | {key: self.coords[key]+np.array([1.0, 0, 0])}
        with self.assertRaisesRegex(ValueError, "repaired bond length deviation"):
            measure(shifted, self.added, self.names)


if __name__ == "__main__":
    unittest.main()
