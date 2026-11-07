"""Fail-closed checks for the exhaustive assembly comparison harness."""

import copy
import json
import unittest

import validate_assembly_imaging_numpy as reference


class AssemblyReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture = json.loads(reference.FIXTURE.read_text())
        cls.output = {"cases": []}
        for case in cls.fixture["cases"]:
            expected = reference.oracle(cls.fixture, case)
            result = {"outcome": expected["outcome"]}
            if expected["outcome"] == "accept":
                result.update(coordinates=expected["coordinates"].tolist(), rg=expected["rg"])
            cls.output["cases"].append({"id": case["id"], "source_unchanged": True, "result": result})

    def test_fixture_has_expected_unique_and_rejected_placements(self):
        records, maxima = reference.compare(self.fixture, self.output)
        self.assertEqual([row["outcome"] for row in records].count("accept"), 4)
        self.assertEqual([row["outcome"] for row in records].count("reject"), 5)
        self.assertEqual(records[-1]["reference_candidate_count"], 27)
        self.assertEqual(maxima, dict.fromkeys(reference.LIMITS, 0.0))

    def test_detects_changed_coordinate_and_nonfinite_rg(self):
        output = copy.deepcopy(self.output)
        output["cases"][0]["result"]["coordinates"][0][0] += 1e-3
        with self.assertRaisesRegex(ValueError, "exceeds"):
            reference.compare(self.fixture, output)
        output = copy.deepcopy(self.output)
        output["cases"][0]["result"]["rg"] = float("nan")
        with self.assertRaisesRegex(ValueError, "non-finite"):
            reference.compare(self.fixture, output)

    def test_detects_wrong_outcome_or_mutated_source(self):
        output = copy.deepcopy(self.output)
        output["cases"][4]["result"]["outcome"] = "accept"
        with self.assertRaisesRegex(ValueError, "acceptance mismatch"):
            reference.compare(self.fixture, output)
        output = copy.deepcopy(self.output)
        output["cases"][0]["source_unchanged"] = False
        with self.assertRaisesRegex(ValueError, "immutability"):
            reference.compare(self.fixture, output)

    def test_rejects_missing_or_misidentified_cases(self):
        output = copy.deepcopy(self.output)
        output["cases"].pop()
        with self.assertRaisesRegex(ValueError, "case count"):
            reference.compare(self.fixture, output)
        output = copy.deepcopy(self.output)
        output["cases"][0]["id"] = "wrong"
        with self.assertRaisesRegex(ValueError, "case identity"):
            reference.compare(self.fixture, output)

    def test_rejects_coordinates_outside_enumeration_domain(self):
        case = copy.deepcopy(self.fixture["cases"][0])
        case["anchors"][0][0] = 20.1
        with self.assertRaisesRegex(ValueError, "wrapped"):
            reference.oracle(self.fixture, case)


if __name__ == "__main__":
    unittest.main()
