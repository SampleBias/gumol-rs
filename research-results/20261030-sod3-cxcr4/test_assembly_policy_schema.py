"""Structural checks for the assembly policy schema."""

import copy
import json
from pathlib import Path
import unittest

try:
    from jsonschema import Draft202012Validator
except ImportError:
    Draft202012Validator = None


SCHEMA = Path(__file__).resolve().parents[2] / "docs/schemas/assembly-policy-v1.schema.json"


@unittest.skipIf(Draft202012Validator is None, "jsonschema is not installed")
class PolicySchemaTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        schema = json.loads(SCHEMA.read_text())
        Draft202012Validator.check_schema(schema)
        cls.validator = Draft202012Validator(schema)
        cls.policy = {
            "policy_schema_version": 1,
            "root_atom": 0,
            "member_representative_atoms": [0, 2],
            "max_bond_angstrom_bits": "4000000000000000",
            "links": [{"first_atom": 0, "second_atom": 2, "max_distance_angstrom_bits": "4008000000000000"}],
        }

    def test_accepts_documented_shape(self):
        self.validator.validate(self.policy)

    def test_rejects_invalid_version_extra_field_and_index(self):
        for key, value in [("policy_schema_version", 2), ("extra", 1), ("root_atom", 128)]:
            policy = copy.deepcopy(self.policy)
            policy[key] = value
            self.assertFalse(self.validator.is_valid(policy))

    def test_rejects_bad_hex_length_case_and_newline(self):
        for value in ["400000000000000", "400000000000000g", "400000000000000A", "4000000000000000\n"]:
            policy = copy.deepcopy(self.policy)
            policy["max_bond_angstrom_bits"] = value
            self.assertFalse(self.validator.is_valid(policy))

    def test_schema_does_not_replace_semantic_validation(self):
        policy = copy.deepcopy(self.policy)
        policy["max_bond_angstrom_bits"] = "0000000000000000"
        policy["links"][0]["second_atom"] = 0
        self.assertTrue(self.validator.is_valid(policy))
        # Zero bounds and same-component links must be rejected by the parser.


if __name__ == "__main__":
    unittest.main()
