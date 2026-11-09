import math
import unittest

import inspect_2jlp_interfaces as inspection


def atom(position, xyz, name="CA"):
    return {"position": position, "residue": "ALA", "atom": name, "alt": "", "xyz": xyz}


class InterfaceTests(unittest.TestCase):
    def test_contacts_match_independent_scalar_enumeration(self):
        left = [atom(1, (0.0, 0.0, 0.0)), atom(1, (0.0, 1.0, 0.0), "CB"),
                atom(2, (10.0, 0.0, 0.0))]
        right = [atom(4, (3.0, 4.0, 0.0)), atom(5, (10.0, 0.0, 0.0))]
        result = inspection.contacts(left, right, (4.0, 5.0))
        for limit in (4.0, 5.0):
            hits = [(a, b) for a in left for b in right
                    if math.dist(a["xyz"], b["xyz"]) <= limit]
            pairs = {(a["position"], b["position"]) for a, b in hits}
            self.assertEqual(result["cutoffs"][str(limit)]["atom_pairs"], len(hits))
            self.assertEqual(result["cutoffs"][str(limit)]["residue_position_pairs"], sorted(pairs))
        self.assertEqual(result["minimum_distance_angstrom"], 0.0)
        self.assertIn((1, 4), result["cutoffs"]["5.0"]["residue_position_pairs"])

    def test_nonfinite_coordinates_and_invalid_cutoffs_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            inspection.contacts([atom(1, (float("nan"), 0, 0))], [atom(2, (0, 0, 0))])
        with self.assertRaisesRegex(ValueError, "positive"):
            inspection.contacts([atom(1, (0, 0, 0))], [atom(2, (0, 0, 0))], (0,))

    def test_alt_selection_is_separate_and_duplicate_atom_is_rejected(self):
        pdb = inspection.SOURCE.read_text(encoding="ascii")
        a = inspection.parse_atoms(pdb, "A")
        b = inspection.parse_atoms(pdb, "B")
        self.assertTrue(all(x["alt"] in ("", "A") for chain in a.values() for x in chain))
        self.assertTrue(all(x["alt"] in ("", "B") for chain in b.values() for x in chain))
        self.assertTrue(any(x["alt"] == "A" for chain in a.values() for x in chain))
        first = next(line for line in pdb.splitlines() if line.startswith("ATOM  ") and line[16] == " ")
        with self.assertRaisesRegex(ValueError, "duplicate atom"):
            inspection.parse_atoms(pdb + "\n" + first, "A")


if __name__ == "__main__":
    unittest.main()
