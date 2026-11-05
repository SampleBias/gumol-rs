#!/usr/bin/env python3
"""Checks for the reduced-state MCPB model-generation probe."""

import hashlib
import json
from pathlib import Path
import re
import shutil
import tempfile
import unittest

from audit_sod3_mcpb_geometry import audit as audit_geometry
from prepare_sod3_reduced_mcpb_probe import build, gaussian_inventory, scaffold_atoms_sha


ROOT = Path(__file__).parent
SCAFFOLD = ROOT / "source/derived/sod3-reference-scaffold.pdb"
AMBERHOME = Path("/tmp/gumol-sod3-ambertools")
PROBE = ROOT / "source/derived/sod3-reduced-mcpb-step1-verified-20261105"


class ReducedMcpbProbeTests(unittest.TestCase):
    @unittest.skipUnless(PROBE.is_dir(), "local reduced MCPB probe is absent")
    def test_geometry_audit_detects_tampered_qm_coordinates(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp) / "probe"
            shutil.copytree(PROBE, directory)
            result = audit_geometry(directory)
            self.assertEqual([m["atoms"] for m in result["models"]], [102, 199])
            name = "REDUCED_PROBE_small_opt.com.UNREVIEWED"
            target = directory / name
            lines = target.read_text().splitlines()
            mark = next(i for i, line in enumerate(lines) if re.fullmatch(r"\s*[+-]?\d+\s+\d+\s*", line))
            fields = lines[mark+1].split()
            fields[1] = str(float(fields[1]) + 0.5)
            lines[mark+1] = " ".join(fields)
            target.write_text("\n".join(lines) + "\n")
            with self.assertRaisesRegex(ValueError, "checksum"):
                audit_geometry(directory)
            summary_path = directory / "summary.json"
            summary = json.loads(summary_path.read_text())
            summary["artifact_sha256"][name] = hashlib.sha256(target.read_bytes()).hexdigest()
            summary_path.write_text(json.dumps(summary))
            with self.assertRaisesRegex(ValueError, "coordinates differ"):
                audit_geometry(directory)

    @unittest.skipUnless(SCAFFOLD.is_file(), "local pinned scaffold is absent")
    def test_scaffold_checksum_ignores_headers_but_detects_coordinate_changes(self):
        with tempfile.TemporaryDirectory() as temp:
            copy = Path(temp) / "scaffold.pdb"
            original = SCAFFOLD.read_text()
            copy.write_text("REMARK different generated header\n" + original)
            self.assertEqual(scaffold_atoms_sha(copy), scaffold_atoms_sha(SCAFFOLD))
            lines = original.splitlines()
            index = next(i for i, line in enumerate(lines) if line.startswith("ATOM  "))
            line = lines[index]
            lines[index] = line[:30] + f"{float(line[30:38]) + 0.1:8.3f}" + line[38:]
            copy.write_text("\n".join(lines) + "\n")
            self.assertNotEqual(scaffold_atoms_sha(copy), scaffold_atoms_sha(SCAFFOLD))

    def test_qm_inventory_checks_charge_parity_and_ambiguity(self):
        with tempfile.TemporaryDirectory() as temp:
            file = Path(temp) / "model.com"
            file.write_text("title\n\n2 1\nH 0 0 0\nH 0 0 1\n\n")
            self.assertEqual(gaussian_inventory(file)["electrons"], 0)
            file.write_text("title\n\n1 1\nH 0 0 0\nH 0 0 1\n\n")
            with self.assertRaisesRegex(ValueError, "charge"):
                gaussian_inventory(file)
            file.write_text("2 1\ntitle\n\n2 1\nH 0 0 0\n\n")
            with self.assertRaisesRegex(ValueError, "uniquely"):
                gaussian_inventory(file)

    @unittest.skipUnless(SCAFFOLD.is_file() and (AMBERHOME / "bin/MCPB.py").is_file(),
                         "local pinned scaffold or temporary AmberTools installation is absent")
    def test_step1_graph_and_unreviewed_outputs(self):
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp) / "probe"
            result = build(SCAFFOLD, AMBERHOME, directory, threads=1)
            self.assertEqual(result["small_model"]["atoms"], 102)
            self.assertEqual(result["large_model"]["atoms"], 199)
            self.assertEqual(result["small_model"]["charge_hypothesis"], 2)
            self.assertEqual(len(result["metal_links"]), 7)
            self.assertEqual(result["reference_disulfides"], [[45, 190], [107, 189]])
            self.assertLess(result["max_source_heavy_coordinate_deviation_A"], 0.002)
            self.assertGreaterEqual(len(result["qm_files_renamed_unreviewed"]), 4)
            self.assertTrue(all((directory / name).is_file() and name.endswith(".UNREVIEWED")
                                for name in result["qm_files_renamed_unreviewed"]))
            for name, expected in result["artifact_sha256"].items():
                self.assertEqual(hashlib.sha256((directory / name).read_bytes()).hexdigest(), expected)
            self.assertEqual(list(directory.glob("*.com")), [])
            with self.assertRaises(FileExistsError):
                build(SCAFFOLD, AMBERHOME, directory, threads=1)


if __name__ == "__main__":
    unittest.main()
