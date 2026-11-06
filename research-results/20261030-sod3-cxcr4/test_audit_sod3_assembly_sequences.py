import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import audit_sod3_assembly_sequences as assembly


def atom(serial, residue, chain, position):
    return f"ATOM  {serial:5d}  CA  {residue:3s} {chain}{position:4d}    0.000   0.000   0.000"


class AssemblyAuditTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.pdb = Path(self.temp.name) / "source.pdb"
        self.fasta = Path(self.temp.name) / "source.fasta"
        self.fasta.write_text(">sp|P08294|synthetic\n" + "A" * 240 + "\n")
        self.pdb.write_text("\n".join(atom(i + 1, "THR", chain, 40)
                                      for i, chain in enumerate("ABCD")) + "\n")

    def run_audit(self):
        with patch.object(assembly, "PDB_HASH", assembly.digest(self.pdb.read_bytes())), \
             patch.object(assembly, "FASTA_HASH", assembly.digest(self.fasta.read_bytes())):
            return assembly.audit(self.pdb, self.fasta)

    def test_audits_each_chain_and_numbering(self):
        result = self.run_audit()
        for chain in "ABCD":
            data = result["chains"][chain]
            self.assertEqual(data["observed_residues"], 1)
            self.assertEqual(data["mismatches"], [{"mature_position": 40, "precursor_position": 58,
                                                   "deposited": "T", "reference": "A"}])
            self.assertIn(213, data["missing_mature_positions"])

    def test_rejects_missing_chain_conflicting_identity_and_changed_input(self):
        original = self.pdb.read_text()
        self.pdb.write_text("\n".join(original.splitlines()[:3]) + "\n")
        with self.assertRaisesRegex(ValueError, "chain D"):
            self.run_audit()
        self.pdb.write_text(original + atom(9, "ALA", "A", 40) + "\n")
        with self.assertRaisesRegex(ValueError, "conflicting"):
            self.run_audit()
        with self.assertRaisesRegex(ValueError, "checksum"):
            assembly.audit(self.pdb, self.fasta)


if __name__ == "__main__":
    unittest.main()
