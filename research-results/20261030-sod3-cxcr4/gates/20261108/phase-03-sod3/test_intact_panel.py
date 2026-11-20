import csv
import itertools
import json
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

import build_processed_model as processing
import build_site_coordinates as sites
from audit_prepared_model import audit_text
from build_common_core import residues, xyz
from build_intact_panel import CORE, PANEL, derive
from build_model_targets import build
from compare_qmmm_geometry import quantum_tables
from inspect_intact_panel import inspect_geometry, panel_report, selections


class IntactPanelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.targets = build()["targets"]
        cls.base = (PANEL / "SOD3_reference.pdb").read_text()
        cls.core = residues(CORE.read_text())
        cls.models = {name: residues((PANEL / f"{name}.pdb").read_text()) for name in cls.targets}

    def test_matched_panel_and_substitutions(self):
        for name, target in self.targets.items():
            pdb = derive(self.base, name)
            self.assertEqual(pdb, (PANEL / f"{name}.pdb").read_text())
            self.assertEqual(audit_text(pdb, target)["status"], "pass")
        for ch in "ABCD":
            ref = self.models["SOD3_reference"][ch]
            ser = self.models["SOD3_C195S_mature"][ch][195]
            self.assertAlmostEqual(math.dist(xyz(ser["CB"]), xyz(ser["OG"])), 1.43, places=2)
            self.assertGreater(np.dot(xyz(ser["OG"]) - xyz(ser["CB"]),
                                      xyz(ref[195]["SG"]) - xyz(ref[195]["CB"])), 0)
            self.assertNotIn("CB", self.models["SOD3_R213G_mature"][ch][213])
            self.assertEqual(self.models["SOD3_N180A_R186A_mature"][ch][186]["CA"][17:20], "ALA")
        self.assertEqual(self.targets["SOD3_N180A_R186A_mature"]["role"], "unranked_control")

    def test_full_chain_readback_and_disclosed_core_edits(self):
        report = json.loads((PANEL/"geometry.json").read_text())
        self.assertEqual(json.loads(json.dumps(panel_report())), report)
        changes = report["reference_repositioned_core_atoms"]
        self.assertEqual({c: set(v) for c, v in changes.items()},
                         {"A": set(), "B": {"204"}, "C": {"204"}, "D": {"37"}})
        self.assertEqual(changes["C"]["204"], ["O"])
        self.assertEqual(sum(len(a) for atoms in changes.values() for a in atoms.values()), 14)
        for ch, rr in self.core.items():
            for i, aa in rr.items():
                for a, row in aa.items():
                    if a not in changes[ch].get(str(i), []):
                        self.assertEqual(self.models["SOD3_reference"][ch][i][a][30:66], row[30:66])
        for model in report["models"].values():
            self.assertFalse(model["peptide_CN_outside_1.15_to_1.80_A"])
            self.assertFalse(model["nonpositive_CA_chiral_volumes"])
            self.assertFalse(model["interresidue_pairs_below_2_A_except_peptide_CN"])

    def test_alternative_terminals(self):
        for filename in ["open-74192.pdb", "paired-AD-BC.pdb"]:
            pdb = (PANEL / "alternatives" / filename).read_text()
            geometry = inspect_geometry(pdb, self.core)
            self.assertFalse(geometry["interresidue_pairs_below_2_A_except_peptide_CN"])
            self.assertFalse(geometry["nonpositive_CA_chiral_volumes"])
            self.assertFalse(geometry["peptide_CN_outside_1.15_to_1.80_A"])
            self.assertFalse(geometry["new_peptide_abs_omega_below_150_deg"])
            pairs = geometry["Cys219_SG_pair_distances_A"]
            if filename.startswith("paired"):
                self.assertLess(max(abs(pairs[k]-2.03) for k in ("AD", "BC")), .005)
            else:
                self.assertGreater(min(pairs.values()), 20)
            for name, target in self.targets.items():
                self.assertEqual(audit_text(derive(pdb, name), target)["status"], "pass")

    def test_endpoint_atom_ids_cross_reference_each_file(self):
        data = (PANEL/"atom-selections.tsv").read_text()
        self.assertEqual(selections(self.models), data)
        records = list(csv.DictReader(data.splitlines(), delimiter="\t"))
        self.assertEqual(sum(r["selection"] == "core_backbone" for r in records), 4*164*4)
        for row in records:
            i, chain = int(row["mature"]), row["chain"]
            self.assertEqual(int(row["precursor"]), i+18)
            for name, model in self.models.items():
                atom = row["atom"]
                if atom == "SG/OG_by_construct":
                    atom = "OG" if name == "SOD3_C195S_mature" else "SG"
                self.assertEqual(int(model[chain][i][atom][6:11]), int(row[name]))

    def test_metal_alternates_and_optional_water(self):
        site_map = sites.deposited_sites()
        for alt, water in itertools.product("AB", ("include", "omit")):
            pdb = sites.place(self.base, alt, water)
            het = [s for s in pdb.splitlines() if s.startswith("HETATM")]
            expected = [s for metals, waters in site_map.values()
                        for s in [metals[f"Cu-{alt}"], metals["Zn"], *(waters if water=="include" else [])]]
            self.assertEqual([line[17:].rstrip() for line in het], [s[17:].rstrip() for s in expected])
            self.assertEqual(len({int(s[6:11]) for s in pdb.splitlines() if s.startswith(("ATOM  ", "HETATM"))}),
                             len(het) + 6796)
        self.assertEqual(sites.local_report(), json.loads((PANEL/"site-comparison.json").read_text()))

    def test_reject_wrong_reference_frame_and_damaged_inventory(self):
        line = self.models["SOD3_reference"]["A"][96]["CA"]
        moved = line[:30] + f"{999.:8.3f}" + line[38:]
        with self.assertRaises(ValueError):
            sites.place(self.base.replace(line, moved), "A", "omit")
        with self.assertRaises(ValueError):
            derive(self.base.replace(line + "\n", ""), "SOD3_C195S_mature")

    def test_processed_alternatives(self):
        for name, (end, aa) in processing.ENDPOINTS.items():
            source = (PANEL / f"{name}.pdb").read_text()
            output = processing.trim(source, name)
            short = "reference" if name == "SOD3_reference" else "R213G"
            self.assertEqual(output, (PANEL/"alternatives"/f"{short}-through-{aa}{end}.pdb").read_text())
            for rr in residues(output).values():
                self.assertEqual(set(rr), set(range(1, end+1)))
                self.assertNotIn(219, rr)
                self.assertAlmostEqual(math.dist(xyz(rr[end]["OXT"]), xyz(rr[end]["C"])), 1.25, places=2)
            self.assertEqual(audit_text(output, self.targets[name])["status"], "fail")

    def test_qmmm_digest_and_reference_geometry(self):
        with tempfile.TemporaryDirectory() as td:
            bad = Path(td)/"unrelated.pdf"
            bad.write_bytes(b"%PDF")
            with self.assertRaisesRegex(ValueError, "digest"):
                quantum_tables(bad)
        report = json.loads((CORE.parent / "qmmm-geometry.json").read_text())
        for state, n, dist in [("oxidized_bridged", 4, 5.837), ("reduced_protonated", 3, 6.854)]:
            site = report["qmmm"][state]
            self.assertEqual(site["Cu_Zn_A"], dist)
            self.assertEqual([a["element"] for a in site["Cu"]], ["N"]*n)
            self.assertEqual(sorted(a["element"] for a in site["Zn"]), ["N"]*3 + ["O"]*2)
            self.assertEqual(len(site["carbon_near_both_Zn_oxygens"]), 1)
