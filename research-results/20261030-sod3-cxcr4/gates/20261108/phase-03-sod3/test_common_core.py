import itertools
import json
import math
from pathlib import Path
import unittest
import xml.etree.ElementTree as ET

import numpy as np

import audit_sequence_panel as source
import build_common_core as builder


HERE = Path(__file__).resolve().parent


def atom_records(pdb):
    return {(line[21], int(line[22:26]), line[12:16].strip()): line
            for line in pdb.splitlines() if line.startswith("ATOM  ")}


def point(line):
    return tuple(map(float, (line[30:38], line[38:46], line[46:54])))


def alignment_rows(text):
    entries = {}
    for entry in text.split(">P1;")[1:]:
        key, header, body = entry.split("\n", 2)
        assert body.strip().endswith("*")
        entries[key] = (header.split(":"), body.strip()[:-1].replace("\n", "").split("/"))
    return entries


class CommonCoreTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model, cls.report = builder.build()
        cls.output = atom_records(cls.model)
        cls.source = source.read_pinned("2jlp.pdb")

    def test_rebuild_matches_all_four_artifacts(self):
        self.assertEqual(self.model.encode(), (HERE / "working-core.pdb").read_bytes())
        self.assertEqual(json.loads(json.dumps(self.report)), json.loads((HERE / "working-core-report.json").read_bytes()))
        for processed, name in ((False, "intact-panel.ali"), (True, "processed-alternatives.ali")):
            self.assertEqual(builder.build_alignment(self.model, processed).encode(), (HERE / name).read_bytes())

    def test_original_records_and_modeled_ranges(self):
        original = atom_records((HERE / "reference-core-inspection.pdb").read_text())
        added = self.output.keys() - original.keys()
        self.assertEqual({(c, p) for c, p, _ in added}, {("C", 37)})
        self.assertEqual({a for _, _, a in added}, {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"})
        self.assertEqual(len(original), 4946)
        for key, before in original.items():
            self.assertEqual(self.output[key][11:], before[11:].rstrip())
        self.assertEqual(self.report["full_target_sequence_check"], "fail")
        self.assertEqual([line[21] for line in self.model.splitlines() if line.startswith("TER   ")], list("ABCD"))
        self.assertEqual(sum(l.startswith("ATOM  ") for l in self.model.splitlines()), len(self.output))

    def test_retained_fragment_is_rigid_and_has_no_severe_external_contacts(self):
        names = [k[2] for k in self.output if k[:2] == ("C", 37)]
        for i, j in itertools.combinations(names, 2):
            lengths = [math.dist(point(self.output[ch, 37, i]), point(self.output[ch, 37, j])) for ch in "CD"]
            self.assertAlmostEqual(*lengths, delta=0.002)
        for ch in "CD":
            n, c, cb, ca = [np.array(point(self.output[ch, 37, k])) for k in ("N", "C", "CB", "CA")]
            self.assertGreater(np.dot(n - ca, np.cross(c - ca, cb - ca)), 0)
        for name in names:
            coord = point(self.output["C", 37, name])
            for (ch, pos, other), line in self.output.items():
                if (ch, pos) == ("C", 37) or (name, ch, pos, other) == ("C", "C", 38, "N"):
                    continue
                self.assertGreaterEqual(math.dist(coord, point(line)), 2)
            for line in self.source.splitlines():
                if line.startswith("HETATM"):
                    self.assertGreaterEqual(math.dist(coord, point(line)), 2)
        ca, c, n, ca2 = [np.array(point(self.output["C", p, k])) for p, k in
                         ((37, "CA"), (37, "C"), (38, "N"), (38, "CA"))]
        self.assertAlmostEqual(math.dist(c, n), 1.3403, places=4)
        normal1, normal2 = np.cross(ca-c, n-c), np.cross(c-n, ca2-n)
        cosine = np.dot(normal1, normal2) / (np.linalg.norm(normal1) * np.linalg.norm(normal2))
        self.assertLess(cosine, math.cos(math.radians(179.9)))

    def test_clashing_fragments_are_absent_including_whole_B_segment(self):
        self.assertEqual({(x["chain"], x["position"]) for x in self.report["graft_trials"] if not x["retained"]},
                         {("A", 37), ("B", 37), ("B", 38), ("B", 205), ("C", 205)})
        self.assertTrue(any(r["atom"][:2] == ("A", 37) and r["source_hetatm_serial"] == 5127
                            for r in self.report["trial_hetero_contacts_below_2A"]))
        for pair in self.report["trial_pairs_below_2A"]:
            self.assertFalse(all(tuple(atom) in self.output for atom in pair["atoms"]))

    def test_alignment_residue_columns_and_processed_endpoints(self):
        canonical = "".join(source.read_pinned("P08294.fasta").splitlines()[1:])[18:]
        for processed in (True, False):
            entries = alignment_rows(builder.build_alignment(self.model, processed))
            header, masks = entries.pop("working-core")
            self.assertEqual(header[2:6], ["38", "A", "205", "D"])
            for chain, mask in zip("ABCD", masks, strict=True):
                self.assertEqual(mask, "".join(aa if (chain, p, "CA") in self.output else "-"
                                               for p, aa in enumerate(canonical, 1)))
            expected = ({"SOD3_reference_through_E209", "SOD3_R213G_mature_through_G213"} if processed
                        else set(source.PANEL))
            self.assertEqual(set(entries), expected)
            for key, (header, rows) in entries.items():
                sequence = list(canonical)
                for pos, (_, aa) in source.PANEL[key.split("_through_")[0]].items():
                    sequence[pos-1] = aa
                end = (213 if "R213G" in key else 209) if processed else 222
                self.assertEqual(header[2:6], ["1", "A", str(end), "D"])
                self.assertEqual(rows, [("".join(sequence[:end]) + "-"*(222-end))] * 4)

    def test_pisa_dimers_and_protein_transforms(self):
        data = (HERE / "sources/2jlp-pisa-multimers-20261120.xml").read_bytes()
        self.assertEqual(source.sha(data), "de08c04bc70dd2bfea725ce75bab586454167cb0559bd6337d58d72ad136c15e")
        entry = ET.fromstring(data).find("pdb_entry")
        self.assertEqual((entry.findtext("pdb_code"), entry.findtext("status")), ("2jlp", "Ok"))
        dimers = []
        for assembly in entry.findall("asm_set/assembly"):
            if int(assembly.findtext("mmsize")) == 0:
                continue
            proteins = [m for m in assembly.findall("molecule") if m.findtext("chain_id") in set("ABCD")]
            self.assertEqual(len(proteins), int(assembly.findtext("mmsize")))
            dimers.append("".join(m.findtext("chain_id") for m in proteins))
            for m in proteins:
                for i in "xyz":
                    self.assertEqual(float(m.findtext("t"+i)), 0)
                    for j in "xyz":
                        self.assertEqual(float(m.findtext("r"+i+j)), float(i == j))
        self.assertCountEqual(dimers, ["AB", "CD"])

    def test_invalid_frame_or_internal_gap_fails(self):
        atom = self.output["D", 37, "CA"]
        with self.assertRaisesRegex(ValueError, "degenerate"):
            builder.backbone_frame(dict.fromkeys(("N", "CA", "C"), atom), ("CA", "N", "C"))
        with self.assertRaisesRegex(ValueError, "contiguous"):
            builder.extend("A", {37: {}, 39: {}}, {})


if __name__ == "__main__":
    unittest.main()
