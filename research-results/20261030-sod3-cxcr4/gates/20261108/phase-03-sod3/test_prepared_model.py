import copy
import unittest

import audit_prepared_model as model
import audit_sequence_panel as source
import build_reference_core as core_builder
import build_model_targets as targets
import inspect_deposited_atom_inventory as inventory
import verify_reference_core


def synthetic_pdb(target):
    """Complete names with artificial coordinates; deliberately not a physical structure."""
    lines, serial = [], 0
    for chain in target["chain_ids"]:
        for pos, code in enumerate(target["candidate_mature_sequence"], start=1):
            residue = model.ONE_TO_THREE[code]
            atoms = sorted(model.BACKBONE | set(model.SIDECHAINS[residue].split()))
            for atom in atoms:
                serial += 1
                lines.append(f"ATOM  {serial:5d} {atom:4s} {residue:3s} {chain}{pos:4d}    "
                             f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{0.0:6.2f}          {atom[0]:>2s}  ")
    return "\n".join(lines) + "\n"


class PreparedModelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.targets = targets.build()["targets"]
        cls.target = cls.targets["SOD3_C195S_mature"]
        cls.pdb = synthetic_pdb(cls.target)

    def test_all_targets_have_expected_roles_and_mutations(self):
        self.assertEqual(self.targets["SOD3_N180A_R186A_mature"]["role"], "unranked_control")
        self.assertEqual([x["mature"] for x in self.targets["SOD3_N180A_R186A_mature"]["substitutions"]], [180, 186])
        self.assertEqual(self.targets["SOD3_R213G_mature"]["candidate_mature_sequence"][212], "G")
        self.assertTrue(all(len(x["candidate_mature_sequence"]) == 222 for x in self.targets.values()))

    def test_complete_artificial_names_pass_but_wrong_construct_fails(self):
        self.assertEqual(model.audit_text(self.pdb, self.target)["status"], "pass")
        ref = model.audit_text(self.pdb, self.targets["SOD3_reference"])
        self.assertEqual(ref["status"], "fail")
        for chain in "ABCD":
            self.assertEqual(ref["chains"][chain]["sequence_mismatches"][0]["position"], 195)

    def test_missing_sidechain_and_chain_are_rejected(self):
        lines = self.pdb.splitlines()
        changed = [line for line in lines if not (line[21] == "A" and int(line[22:26]) == 195 and line[12:16].strip() == "OG")]
        result = model.audit_text("\n".join(changed), self.target)
        self.assertEqual(result["status"], "fail")
        self.assertEqual(result["chains"]["A"]["atom_inventory_issues"][0]["missing"], ["OG"])
        missing_chain = "\n".join(line for line in lines if line[21] != "D")
        self.assertEqual(len(model.audit_text(missing_chain, self.target)["chains"]["D"]["missing_positions"]), 222)

    def test_alternate_location_and_nonfinite_coordinate_are_rejected(self):
        lines = self.pdb.splitlines()
        lines[0] = lines[0][:16] + "A" + lines[0][17:]
        lines[1] = lines[1][:30] + f"{'nan':>8}" + lines[1][38:]
        result = model.audit_text("\n".join(lines), self.target)
        self.assertEqual(result["status"], "fail")
        self.assertTrue(any("alternate" in e["error"] for e in result["errors"]))
        self.assertTrue(any("nonfinite" in e["error"] for e in result["errors"]))

    def test_bad_target_and_empty_model_do_not_pass(self):
        bad = copy.deepcopy(self.target)
        bad["chain_ids"] = ["A"]
        with self.assertRaisesRegex(ValueError, "invalid target"):
            model.audit_text(self.pdb, bad)
        self.assertEqual(model.audit_text("", self.target)["status"], "fail")

    def test_deposited_alternate_filters_do_not_create_a_complete_model(self):
        pdb = source.read_pinned("2jlp.pdb")
        for alt in "AB":
            result = model.audit_text(inventory.select_alternate(pdb, alt), self.targets["SOD3_reference"])
            self.assertEqual(result["status"], "fail")
            for chain in "ABCD":
                self.assertEqual(result["chains"][chain]["sequence_mismatches"][0]["position"], 40)
                self.assertFalse(result["chains"][chain]["atom_inventory_issues"])

    def test_reference_core_changes_only_expected_atoms_and_rejects_tampering(self):
        pdb = source.read_pinned("2jlp.pdb")
        core = core_builder.build(pdb)
        check = verify_reference_core.verify(pdb, core)
        self.assertEqual(check["removed_thr40_sidechain_atom_records"], 8)
        result = model.audit_text(core, self.targets["SOD3_reference"])
        self.assertEqual(result["status"], "fail")
        for chain in "ABCD":
            self.assertFalse(result["chains"][chain]["sequence_mismatches"])
            self.assertFalse(result["chains"][chain]["atom_inventory_issues"])
            self.assertIn(213, result["chains"][chain]["missing_positions"])
        lines = core.splitlines()
        i = next(i for i, line in enumerate(lines) if line.startswith("ATOM  "))
        lines[i] = lines[i][:30] + f"{999.0:8.3f}" + lines[i][38:]
        with self.assertRaisesRegex(ValueError, "unexpected atom record change"):
            verify_reference_core.verify(pdb, "\n".join(lines))


if __name__ == "__main__":
    unittest.main()
