#!/usr/bin/env python3
"""Validate the deposited active CXCR4 scaffold extraction."""

import tempfile
import unittest
from pathlib import Path

from prepare_cxcr4_active_scaffold import build


ROOT = Path(__file__).parent
CIF = ROOT / "source/8k3z.cif"
FASTA = ROOT / "source/P61073.fasta"


@unittest.skipUnless(CIF.is_file() and FASTA.is_file(), "local checksum-verified structural sources are absent")
class Cxcr4ActiveScaffoldTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.out = Path(cls.tmp.name) / "scaffold"
        cls.result = build(CIF, FASTA, cls.out)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_sequence_connectivity_and_unresolved_tail(self):
        r = self.result
        self.assertEqual(r["observed_residues"], 296)
        self.assertEqual(r["observed_atoms"], 2390)
        self.assertEqual(r["sequence_mismatches"], [])
        self.assertAlmostEqual(r["peptide_229_230_C_N_A"], 1.33610254, places=7)
        self.assertLessEqual(r["max_output_coordinate_deviation_A"], 0.001)
        self.assertIn(334, r["missing_canonical_residues"])
        self.assertIn(343, r["missing_canonical_residues"])
        self.assertEqual(r["missing_terminal_atoms_reported_by_pdbfixer"], {"320": ["OXT"]})

    def test_rejects_replaced_source_and_existing_output(self):
        invalid = Path(self.tmp.name) / "invalid.cif"
        invalid.write_text("data_invalid\n")
        with self.assertRaisesRegex(ValueError, "checksum"):
            build(invalid, FASTA, Path(self.tmp.name) / "invalid-output")
        with self.assertRaises(FileExistsError):
            build(CIF, FASTA, self.out)


if __name__ == "__main__":
    unittest.main()
