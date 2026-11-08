import copy
import json
import math
import unittest

import validate_phase02_amber_ewald_pairs as validation


class EwaldPairComparisonTests(unittest.TestCase):
    def setUp(self):
        self.charges = [0.4, -0.3, 0.2, -0.4, 0.3, -0.2]
        self.valid = {
            "schema_version": 1,
            "coulomb_energy_kj_mol": -1.0,
            "other_energy_kj_mol": 0.0,
            "forces_kj_mol_nm": [[0.0, 0.0, 0.0] for _ in range(6)],
        }

    def test_topologies_encode_distinct_charge_and_scaling_inputs(self):
        amber = validation.amber_topology(self.charges, 2.0)
        reference = validation.gromacs_topology(self.charges, 2.0)
        self.assertIn("%FLAG SCEE_SCALE_FACTOR\n%FORMAT(5E16.8)\n  2.00000000E+00", amber)
        self.assertIn("1 2 yes 0.5 0.5000000000000000", reference)
        self.assertIn("1 CT 1 CHN C1 1 0.40000000 12.0", reference)
        self.assertIn("1 CT 2 FRE C6 2 -0.20000000 12.0", reference)
        self.assertNotEqual(amber, validation.amber_topology(self.charges, 2.0, True))

    def test_rejects_nonfinite_or_wrong_shape(self):
        validation.validate_gumol(self.valid)
        for field, value in [("coulomb_energy_kj_mol", math.nan), ("other_energy_kj_mol", 0.01),
                             ("forces_kj_mol_nm", [[0.0, 0.0, 0.0]])]:
            result = copy.deepcopy(self.valid)
            result[field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                validation.validate_gumol(result)

    def test_outside_fixture_places_both_exceptions_beyond_cutoff(self):
        fixture = json.loads((validation.GATE / "amber-ewald-pairs-outside-fixture.json").read_text())
        for frame in fixture["frames_nm"]:
            for i in (0, 1):
                distance = math.dist(frame[i], frame[4])
                self.assertGreater(distance, 1.0)
                self.assertLess(distance, 2.0)


if __name__ == "__main__":
    unittest.main()
