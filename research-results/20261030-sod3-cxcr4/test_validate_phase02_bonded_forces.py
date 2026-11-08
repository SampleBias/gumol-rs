"""Checks the Phase 2 reference comparator's failure behavior."""

import copy
import json
from pathlib import Path
import tempfile
import unittest

import validate_phase02_bonded_forces as check


def frames(offset=0.0):
    return [{"energies_kj_mol": {"bond": offset + i, "angle": offset + 2 * i, "torsion": offset - i},
             "forces_kj_mol_nm": [[0.0, 0.0, 0.0] for _ in range(5)]} for i in range(4)]


class BondedForceComparisonTests(unittest.TestCase):
    def test_energy_changes_allow_constant_offset_and_check_every_value(self):
        result = check.compare(frames(100.0), frames())
        self.assertEqual(result["status"], "passed")
        self.assertEqual(len(result["force_checks"]), 60)
        self.assertEqual(len(result["energy_change_checks"]), 9)
        changed = frames(100.0)
        changed[2]["forces_kj_mol_nm"][4][1] = 0.010001
        changed[3]["energies_kj_mol"]["angle"] += 0.02
        result = check.compare(changed, frames())
        self.assertEqual(result["status"], "failed")
        self.assertEqual(result["failed_force_checks"], 1)
        self.assertEqual(result["failed_energy_change_checks"], 1)

    def test_nonfinite_missing_and_wrong_shapes_are_errors(self):
        for mutate in (lambda f: f[0]["forces_kj_mol_nm"][0].pop(),
                       lambda f: f[1]["energies_kj_mol"].pop("angle"),
                       lambda f: f[1]["forces_kj_mol_nm"][0].__setitem__(0, float("nan")),
                       lambda f: f.pop()):
            data = frames()
            mutate(data)
            with self.assertRaises(ValueError):
                check.compare(data, frames())

    def test_rejects_mismatched_or_multiple_reference_rows(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "values.xvg"
            path.write_text("# header\n0 1 2\n")
            self.assertEqual(check.xvg_row(path, 3), [0.0, 1.0, 2.0])
            path.write_text("0 1 nan\n")
            with self.assertRaises(ValueError):
                check.xvg_row(path, 3)
            path.write_text("0 1 2\n1 2 3\n")
            with self.assertRaises(ValueError):
                check.xvg_row(path, 3)

    def test_energy_column_names_and_units_must_match(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "energy.xvg"
            correct = ('@    yaxis  label "(kJ/mol)"\n@ s0 legend "Bond"\n'
                       '@ s1 legend "Angle"\n@ s2 legend "Proper Dih."\n0 1 2 3\n')
            path.write_text(correct)
            check.verify_energy_legend(path)
            for invalid in (correct.replace('"Angle"', '"Bond"'), correct.replace('kJ/mol', 'kcal/mol')):
                path.write_text(invalid)
                with self.assertRaisesRegex(ValueError, "labels or units"):
                    check.verify_energy_legend(path)

    def test_fixture_rejects_duplicate_or_unrepresentable_coordinates(self):
        original = json.loads(check.FIXTURE.read_text())
        check.validate_fixture(original)
        duplicate = copy.deepcopy(original)
        duplicate["frames_nm"][1] = duplicate["frames_nm"][0]
        with self.assertRaises(ValueError):
            check.validate_fixture(duplicate)
        rounded = copy.deepcopy(original)
        rounded["frames_nm"][0][0][0] += 0.0001
        with self.assertRaises(ValueError):
            check.validate_fixture(rounded)


if __name__ == "__main__":
    unittest.main()
