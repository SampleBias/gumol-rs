import copy
import json
import unittest
from unittest.mock import patch

import audit_sequence_panel as audit


class PanelAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = "".join(audit.read_pinned("P08294.fasta").splitlines()[1:])
        cls.panel = json.loads((audit.STUDY / "candidate-sequences.json").read_bytes())["sequences"]
        cls.pdb = audit.read_pinned("2jlp.pdb")

    def test_panel_and_coordinate_sites(self):
        panel = audit.validate_panel(self.reference, self.panel)
        self.assertEqual(panel["SOD3_R213G_mature"]["substitutions"],
                         [{"mature": 213, "precursor": 231, "from": "R", "to": "G"}])
        chains = audit.inspect_coordinates(self.pdb, self.reference)
        self.assertEqual([chains[c]["observed_count"] for c in "ABCD"], [168, 166, 167, 169])
        for c in "ABCD":
            self.assertEqual(chains[c]["panel_sites"], {"180": "N", "186": "R", "195": "C", "213": None})

    def test_rejects_extra_substitution_even_with_recomputed_hash(self):
        panel = copy.deepcopy(self.panel)
        record = panel["SOD3_C195S_mature"]
        record["sequence"] = "A" + record["sequence"][1:]
        record["sha256"] = audit.sha(record["sequence"].encode("ascii"))
        with self.assertRaisesRegex(ValueError, "unexpected substitutions"):
            audit.validate_panel(self.reference, panel)

    def test_rejects_wrong_mutation_and_stale_checksum(self):
        panel = copy.deepcopy(self.panel)
        panel["SOD3_R213G_mature"]["sequence"] = self.reference
        with self.assertRaisesRegex(ValueError, "checksum"):
            audit.validate_panel(self.reference, panel)
        panel["SOD3_R213G_mature"]["sha256"] = audit.sha(self.reference.encode("ascii"))
        with self.assertRaisesRegex(ValueError, "unexpected substitutions"):
            audit.validate_panel(self.reference, panel)

    def test_rejects_missing_chain_and_checksum_mismatch(self):
        without_d = "\n".join(line for line in self.pdb.splitlines()
                              if not (line.startswith("ATOM  ") and line[21] == "D"))
        with self.assertRaisesRegex(ValueError, "empty chain: D"):
            audit.inspect_coordinates(without_d, self.reference)
        with patch.dict(audit.PINS, {"P08294.fasta": "0" * 64}):
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                audit.read_pinned("P08294.fasta")


if __name__ == "__main__":
    unittest.main()
