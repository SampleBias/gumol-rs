"""Check that the distributed Amber files are the panel used for static verification."""

import hashlib
import json
import lzma
import shutil
import tarfile
import tempfile
import unittest
from pathlib import Path

from audit_reference_startup import CONFIG, RECORDS, audit


MEMBRANES = Path(__file__).resolve().parent / "membranes"
FILES = {"build.json", "import.toml", "system.inpcrd", "system.prmtop",
         "solute-atoms.tsv", "tm-amber-indices.txt"}


class MembraneArchiveTests(unittest.TestCase):
    def test_conditioned_checkpoint_and_both_projectors_pass_the_original_limits(self):
        panel = json.loads((MEMBRANES / "panel-readback.json").read_bytes())
        cpu = json.loads((RECORDS / "cpu-readback.json").read_bytes())
        history = json.loads((RECORDS / "conditioning.json").read_bytes())
        replay = json.loads((RECORDS / "water-replay-cpu.json").read_bytes())
        point = json.loads((RECORDS / "fine-point.json").read_bytes())
        parent = panel["models"][cpu["label"]]["static_comparison"]
        self.assertEqual(cpu["topology_sha256"], parent["topology_sha256"])
        self.assertEqual(cpu["coordinates_sha256"], parent["coordinate_sha256"])
        self.assertEqual(cpu["stages"][:-1], history["stages"])
        self.assertEqual(replay["stages"][:-1], history["stages"][:-1])
        for index, name in ((11, "stage-11"), (12, "conditioned")):
            with lzma.open(RECORDS / f"{name}.inpcrd.xz", "rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            self.assertEqual(digest, history["stages"][index]["restart_sha256"])
        self.assertEqual(digest, point["coordinate_sha256"])
        self.assertEqual(digest, cpu["resumed_from_sha256"])
        self.assertEqual(digest, cpu["stages"][-1]["restart_sha256"])
        self.assertEqual(point["topology_sha256"], parent["topology_sha256"])
        for record in (replay["stages"][-1], cpu["stages"][-1]):
            self.assertTrue(record["fixed_cell_screens_pass"])
            self.assertEqual(record["platform"], "CPU")
            self.assertEqual(record["restraint_k"], 0)
            self.assertEqual(record["intermolecular_heavy_pairs_below_2A"], 0)
            self.assertLessEqual(record["constraint_relative_error_after_readback"], 1e-4)
            self.assertLessEqual(record["tangent_component_rms_kJ_mol_nm"], 10.)
            self.assertLessEqual(record["max_atom_norm_kJ_mol_nm"], 100.)
            self.assertLessEqual(record["max_residue_rms_kJ_mol_nm"], 25.)
        for engine in ("gumol", "openmm"):
            screen = point["projected_force_screens"][engine]
            self.assertTrue(screen["passed"])
            self.assertLessEqual(screen["component_rms_kJ_mol_nm"], 10.)
            self.assertLessEqual(screen["max_atom_norm_kJ_mol_nm"], 100.)
            self.assertLessEqual(screen["max_residue_rms_kJ_mol_nm"], 25.)

    def test_native_startup_reaudits_raw_history_and_rejects_incomplete_samples(self):
        expected = json.loads((RECORDS / "cpu-startup.json").read_bytes())
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            with tarfile.open(MEMBRANES / "reference.tar.xz") as archive:
                with (work / "system.prmtop").open("wb") as out:
                    shutil.copyfileobj(archive.extractfile(f"{RECORDS.name}/system.prmtop"), out)
            with lzma.open(RECORDS / "conditioned.inpcrd.xz", "rb") as src, (work / "conditioned.inpcrd").open("wb") as out:
                shutil.copyfileobj(src, out)
            with tarfile.open(RECORDS / "startup-records.tar.xz") as archive:
                for name in ("constraints.jsonl", "startup.dat", "startup-result.json"):
                    (work / name).write_bytes(archive.extractfile(name).read())
            shutil.copyfile(CONFIG, work / "input.toml")
            # Binary identity is machine-specific. All captured output is portable.
            binary = Path(__file__)
            result = audit(work, work / "startup-result.json", binary)
            self.assertEqual(result.pop("binary_sha256"), hashlib.sha256(binary.read_bytes()).hexdigest())
            self.assertRegex(expected.pop("binary_sha256"), r"^[0-9a-f]{64}$")
            self.assertEqual(result, expected)
            samples = work / "startup.dat"
            samples.write_text("\n".join(samples.read_text().splitlines()[:-1])+"\n")
            with self.assertRaisesRegex(ValueError, "sample missing"):
                audit(work, work / "startup-result.json", binary)

    def test_reference_checkpoint_matches_cpu_measurement(self):
        records = MEMBRANES / "conditioning"
        endpoint = json.loads((records / "endpoint.json").read_bytes())
        measurement = json.loads((records / "checkpoint-readback.json").read_bytes())
        source = json.loads((MEMBRANES / "panel-readback.json").read_bytes())
        start = source["models"][endpoint["label"]]["static_comparison"]
        self.assertEqual(endpoint["topology_sha256"], start["topology_sha256"])
        self.assertEqual(endpoint["coordinates_sha256"], start["coordinate_sha256"])
        self.assertEqual(endpoint["stages"], measurement["stages"][:-1])
        checked = measurement["stages"][-1]
        self.assertEqual(checked["platform"], "CPU")
        self.assertTrue(checked["checkpoint_measurement_only"])
        self.assertEqual(checked["restraint_k"], 0)
        with lzma.open(records / "endpoint.inpcrd.xz", "rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        self.assertEqual(endpoint["stages"][-1]["restart_sha256"], digest)
        self.assertEqual(measurement["resumed_from_sha256"], digest)
        self.assertEqual(checked["restart_sha256"], digest)

    def test_all_archives_match_static_readback(self):
        panel = json.loads((MEMBRANES / "panel-readback.json").read_bytes())
        constructs = ("reference", "R334X", "E343K", "E343D")
        self.assertEqual(set(panel["archives"]), {v + ".tar.xz" for v in constructs})
        self.assertEqual(len(panel["models"]), 8)
        for construct in constructs:
            with self.subTest(construct=construct):
                archive = MEMBRANES / (construct + ".tar.xz")
                with archive.open("rb") as stream:
                    self.assertEqual(hashlib.file_digest(stream, "sha256").hexdigest(),
                                     panel["archives"][archive.name])
                labels = [f"CXCR4_{construct}-{seed}" for seed in (41001, 41002)]
                hashes, builds = {}, {}
                with tarfile.open(archive, "r|xz") as tar:
                    for member in tar:
                        if member.isdir():
                            continue
                        self.assertTrue(member.isfile())
                        self.assertNotIn(member.name, hashes)
                        stream = tar.extractfile(member)
                        if member.name.endswith("/build.json"):
                            data = stream.read()
                            builds[member.name.split("/")[0]] = json.loads(data)
                            hashes[member.name] = hashlib.sha256(data).hexdigest()
                        else:
                            hashes[member.name] = hashlib.file_digest(stream, "sha256").hexdigest()
                self.assertEqual(set(hashes), {f"{label}/{name}" for label in labels for name in FILES})
                for label in labels:
                    build = builds[label]
                    result = panel["models"][label]
                    self.assertEqual(build["label"], label)
                    self.assertEqual(set(build["files_sha256"]), FILES - {"build.json"})
                    for name, digest in build["files_sha256"].items():
                        self.assertEqual(hashes[f"{label}/{name}"], digest)
                    static = result["static_comparison"]
                    self.assertEqual(static["coordinate_sha256"], hashes[f"{label}/system.inpcrd"])
                    self.assertEqual(static["topology_sha256"], hashes[f"{label}/system.prmtop"])
                    self.assertEqual(static["label"], label)
                    self.assertTrue(static["passes_static_comparison"])
                    self.assertLess(abs(static["delta_potential_kJ_mol_per_atom"]), 0.01)
                    self.assertLess(static["force_rms_component_difference_kJ_mol_nm"], 2.)
                    self.assertEqual(result["gumol_validation"]["atoms"], build["system_atoms"])
                    self.assertEqual(result["amber_readback"]["tm_indices"], 592)
                first, second = (builds[label]["files_sha256"] for label in labels)
                self.assertEqual(first["system.prmtop"], second["system.prmtop"])
                self.assertNotEqual(first["system.inpcrd"], second["system.inpcrd"])
