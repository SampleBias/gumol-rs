#!/usr/bin/env python3
"""Checks on source coordinates and explicit SOD3 cluster hypotheses."""

import tempfile
import unittest
import math
from pathlib import Path

from audit_sod3_metal_conformers import atom
from build_sod3_capped_clusters import build


ROOT = Path(__file__).parent


class ClusterBuildTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not (ROOT / "source/2jlp.pdb").exists():
            raise unittest.SkipTest("checksum-verified 2JLP source is not present locally")
        cls.tmp = tempfile.TemporaryDirectory()
        cls.output = Path(cls.tmp.name) / "clusters"
        cls.manifest = build(ROOT / "source/2jlp.pdb", cls.output)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def read_atoms(self, name):
        return [atom(line) for line in (self.output / name).read_text().splitlines()
                if line.startswith(("ATOM  ", "HETATM"))]

    def test_coordinates_remain_in_original_units_and_metal_alternates_match(self):
        for state, expected_cu in (("oxidized-bridged", (16.586, 2.363, 22.254)),
                                   ("reduced-unbridged", (17.462, 1.731, 21.738))):
            atoms = self.read_atoms(f"{state}-water-absent.pdb")
            protein_n = next(a for a in atoms if a["chain"] == "A" and a["resid"] == 96 and a["name"] == "N")
            copper = next(a for a in atoms if a["residue"] == "CU")
            self.assertEqual(protein_n["xyz"], (19.282, 1.320, 18.016))
            self.assertEqual(copper["xyz"], expected_cu)

    def test_state_and_water_hypotheses(self):
        self.assertEqual(len(self.manifest["models"]), 4)
        for state in ("oxidized-bridged", "reduced-unbridged"):
            absent = self.read_atoms(f"{state}-water-absent.pdb")
            present = self.read_atoms(f"{state}-water-present.pdb")
            self.assertEqual(len(present) - len(absent), 3)
            his = [a for a in absent if a["chain"] == "B" and a["resid"] == 113]
            names = {a["name"] for a in his}
            self.assertNotIn("HD1", names)
            self.assertEqual("HE2" in names, state == "reduced-unbridged")
            self.assertEqual({a["residue"] for a in his}, {"HIN" if state == "oxidized-bridged" else "HIS"})
        for result in self.manifest["models"]:
            self.assertEqual(result["max_source_coordinate_deviation_A"], 0.0)
            self.assertEqual((result["electron_count_for_hypothesized_charge"]
                              + result["candidate_multiplicity_not_validated"]) % 2, 1)
            atoms = self.read_atoms(result["file"])
            hydrogen_atoms = [a for a in atoms if a["element"] == "H"]
            expected = []
            for i, first in enumerate(hydrogen_atoms):
                for second in hydrogen_atoms[i+1:]:
                    if (first["chain"], first["resid"]) == (second["chain"], second["resid"]):
                        continue
                    if math.dist(first["xyz"], second["xyz"]) < 1.8:
                        expected.append((first["chain"], first["resid"], first["name"],
                                         second["chain"], second["resid"], second["name"]))
            self.assertEqual(len(result["inter_residue_H_H_below_1_8_A"]), len(expected))

    def test_rejects_changed_source_and_existing_output(self):
        fake = Path(self.tmp.name) / "fake.pdb"
        fake.write_text("END\n")
        with self.assertRaisesRegex(ValueError, "checksum"):
            build(fake, Path(self.tmp.name) / "invalid")
        with self.assertRaises(FileExistsError):
            build(ROOT / "source/2jlp.pdb", self.output)


if __name__ == "__main__":
    unittest.main()
