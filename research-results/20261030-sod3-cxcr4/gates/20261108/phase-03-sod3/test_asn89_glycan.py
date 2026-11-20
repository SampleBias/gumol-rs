import json
import unittest

import numpy as np

from audit_sequence_panel import sha
from build_asn89_glycan import LINKS, PINS, build, donor, settle_tips, template
from build_common_core import residues, xyz
from build_intact_panel import PANEL
from check_glycopeptide import link_atoms


class Asn89GlycanTests(unittest.TestCase):
    def test_graft_preserves_the_chirality_of_the_sialic_anomeric_centres(self):
        _, labels, _, points, bonds = template()
        points, metrics = settle_tips(labels,points)
        tip,_ = donor("4q6y")
        def chirality(oxygen,c1,c3,o6):
            return np.sign(np.linalg.det(np.array([c1-oxygen,c3-oxygen,o6-oxygen])))
        native = chirality(xyz(tip[6]["O6"]), *(xyz(tip[7][name]) for name in ("C1","C3","O6")))
        self.assertNotEqual(native,0)
        self.assertEqual(len(bonds),len(labels))
        for gal,sia in ((6,11),(10,12)):
            o = points[labels.index((gal,"O6"))]
            neighbors = [points[labels.index((sia,a))] for a in ("C1","C3","O6")]
            self.assertEqual(chirality(o,*neighbors),native)
            c2 = points[labels.index((sia,"C2"))]
            angles = [np.degrees(np.arccos(np.dot(o-c2,p-c2)/(np.linalg.norm(o-c2)*np.linalg.norm(p-c2)))) for p in neighbors]
            self.assertTrue(all(100. < a < 120. for a in angles))
        self.assertGreaterEqual(metrics["closest_nonlinked_interresidue_A"],2.20)

    def test_all_constructs_preserve_the_protein_and_connect_four_glycans(self):
        study = json.loads((PANEL/"glycan-alternatives.json").read_bytes())
        self.assertEqual(study["source_fragments"],PINS)
        self.assertEqual(len(study["constructs"]),4)
        for name, observed in study["constructs"].items():
            pdb, report = build(name)
            self.assertEqual(sha(pdb.encode("ascii")),observed["product_sha256"])
            if name == "SOD3_reference":
                self.assertEqual(pdb,(PANEL/"alternatives"/"reference-Asn89-glycan.pdb").read_text())
            original, generated = residues((PANEL/f"{name}.pdb").read_text()),residues(pdb)
            rows = pdb.splitlines()
            links = [link_atoms(r) for r in rows if r.startswith("LINK")]
            self.assertEqual(len(links),48)
            self.assertEqual(sum(r.startswith("HETATM") for r in rows),644)
            for c,g in zip("ABCD","EFGH"):
                expected = {((g,n,a) if n else (c,89,a),(g,m,b)) for n,a,m,b in LINKS}
                self.assertTrue(expected.issubset(links))
                for j, atoms in original[c].items():
                    self.assertEqual(atoms.keys(),generated[c][j].keys())
                    for atom,r in atoms.items():
                        if j!=89 or atom not in ("CG","OD1","ND2"):
                            self.assertEqual(r,generated[c][j][atom])
                self.assertGreaterEqual(report["chains"][c]["minimum_external_nonlinked_A"],2.2)
            from build_site_coordinates import place
            for alt in "AB":
                for treatment in ("include","omit"):
                    combined = place(pdb,alt,treatment,glycosylated=True).splitlines()
                    identity = observed["combined_metal_views"][f"Cu-{alt}/water-{treatment}"]
                    self.assertEqual(identity["protein_selection_rows_checked"],2708)
                    self.assertEqual(sha(("\n".join(combined)+"\n").encode("ascii")),identity["product_sha256"])
                    atoms = [r for r in combined if r.startswith(("ATOM  ","HETATM"))]
                    self.assertEqual(len({int(r[6:11]) for r in atoms}),len(atoms))
                    for metal in ("CU","ZN"):
                        self.assertEqual(sum(r[76:78].strip()==metal for r in atoms),4)
                    self.assertEqual(any(r[17:20]=="HOH" for r in atoms),treatment=="include")
                    self.assertEqual([r for r in combined if r.startswith(("LINK","CONECT"))],
                                     [r for r in rows if r.startswith(("LINK","CONECT"))])
            edges = {}
            for r in rows:
                if r.startswith("CONECT"):
                    center,*neighbors = map(int,r[6:].split())
                    self.assertEqual(len(set(neighbors)),len(neighbors))
                    edges[center]=set(neighbors)
            self.assertEqual(sum(map(len,edges.values()))//2,4*(161+12))
            for a,others in edges.items():
                self.assertTrue(all(a in edges[b] for b in others))
