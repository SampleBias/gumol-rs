"""Check that the distributed Amber files are the panel used for static verification."""

import hashlib
import json
import lzma
import re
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

    def replay_startup(self, records, work):
        expected = json.loads((records / "cpu-startup.json").read_bytes())
        construct = records.name.removeprefix("CXCR4_").split("-")[0]
        with tarfile.open(MEMBRANES / f"{construct}.tar.xz") as archive:
            with (work / "system.prmtop").open("wb") as out:
                shutil.copyfileobj(archive.extractfile(f"{records.name}/system.prmtop"), out)
        with lzma.open(records / "conditioned.inpcrd.xz", "rb") as src, (work / "conditioned.inpcrd").open("wb") as out:
            shutil.copyfileobj(src, out)
        with tarfile.open(records / "startup-records.tar.xz") as archive:
            for name in ("constraints.jsonl", "startup.dat", "startup-result.json"):
                (work / name).write_bytes(archive.extractfile(name).read())
            log = archive.extractfile("startup.log").read().decode()
        point = json.loads((records / "fine-point.json").read_bytes())
        mesh = re.search(r"PME grid set to (\d+)x(\d+)x(\d+) \(order 6, spacing target 0\.5 Å\)", log)
        self.assertIsNotNone(mesh)
        self.assertEqual(list(map(int, mesh.groups())), point["grid"])
        self.assertEqual(point["grid"], [256, 270, 350])
        alpha = re.search(r"cutoff = 10, alpha = ([0-9.eE+-]+)", log)
        self.assertIsNotNone(alpha)
        self.assertEqual(10*float(alpha[1]), point["alpha_per_nm"])
        self.assertLess(abs(point["delta_potential_kJ_mol_per_atom"]), .01)
        self.assertLess(point["force_rms_component_difference_kJ_mol_nm"], 2.)
        for engine in ("gumol", "openmm"):
            screen = point["projected_force_screens"][engine]
            self.assertLessEqual(screen["component_rms_kJ_mol_nm"], 10.)
            self.assertLessEqual(screen["max_atom_norm_kJ_mol_nm"], 100.)
            self.assertLessEqual(screen["max_residue_rms_kJ_mol_nm"], 25.)
        shutil.copyfile(CONFIG, work / "input.toml")
        # Binary identity is machine-specific. All captured output is portable.
        binary = Path(__file__)
        result = audit(work, work / "startup-result.json", binary, records)
        self.assertEqual(result.pop("binary_sha256"), hashlib.sha256(binary.read_bytes()).hexdigest())
        self.assertRegex(expected.pop("binary_sha256"), r"^[0-9a-f]{64}$")
        self.assertEqual(result, expected)

    def test_native_startup_reaudits_raw_history_and_rejects_incomplete_samples(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            binary = Path(__file__)
            self.replay_startup(RECORDS, work)
            # The two reference seeds share a topology but have different starting coordinates.
            mixed = work / "mixed-seeds"
            mixed.mkdir()
            for filename in ("cpu-readback.json", "fine-point.json"):
                receipt = json.loads((RECORDS / filename).read_bytes())
                receipt["label"] = "CXCR4_reference-41002"
                (mixed / filename).write_text(json.dumps(receipt))
            with self.assertRaisesRegex(ValueError, "startup inputs differ"):
                audit(work, work / "startup-result.json", binary, mixed)
            samples = work / "startup.dat"
            samples.write_text("\n".join(samples.read_text().splitlines()[:-1])+"\n")
            with self.assertRaisesRegex(ValueError, "sample missing"):
                audit(work, work / "startup-result.json", binary)

    def test_additional_prepared_models_replay_from_the_archived_coordinates(self):
        panel = json.loads((MEMBRANES / "panel-readback.json").read_bytes())["models"]
        prepared = sorted(path for path in RECORDS.parent.iterdir() if path.is_dir())
        self.assertEqual({path.name for path in prepared}, set(panel))
        for records in prepared:
            if records == RECORDS:
                continue
            with self.subTest(label=records.name):
                parent = panel[records.name]["static_comparison"]
                history = json.loads((records / "conditioning.json").read_bytes())
                cpu = json.loads((records / "cpu-readback.json").read_bytes())
                self.assertEqual(cpu["label"], records.name)
                self.assertEqual(cpu["stages"][:-1], history["stages"])
                for receipt in (history, cpu):
                    self.assertEqual(receipt["label"], records.name)
                    self.assertEqual(receipt["topology_sha256"], parent["topology_sha256"])
                    self.assertEqual(receipt["coordinates_sha256"], parent["coordinate_sha256"])
                with lzma.open(records / "conditioned.inpcrd.xz", "rb") as stream:
                    digest = hashlib.file_digest(stream, "sha256").hexdigest()
                self.assertEqual(cpu["resumed_from_sha256"], digest)
                for stage in cpu["stages"]:
                    self.assertLessEqual(stage["energy_after_kJ_mol"], stage["energy_before_kJ_mol"] + 1e-5)
                    self.assertLessEqual(stage["constraint_relative_error_after_readback"], 1e-4)
                for stage in cpu["stages"][-2:]:
                    self.assertEqual(stage["restart_sha256"], digest)
                    self.assertTrue(stage["fixed_cell_screens_pass"])
                    self.assertEqual(stage["restraint_k"], 0)
                    self.assertEqual(stage["intermolecular_heavy_pairs_below_2A"], 0)
                    self.assertLessEqual(stage["tangent_component_rms_kJ_mol_nm"], 10.)
                    self.assertLessEqual(stage["max_atom_norm_kJ_mol_nm"], 100.)
                    self.assertLessEqual(stage["max_residue_rms_kJ_mol_nm"], 25.)
                self.assertEqual(cpu["stages"][-1]["platform"], "CPU")
                self.assertTrue(cpu["stages"][-1]["checkpoint_measurement_only"])
                with tempfile.TemporaryDirectory() as tmp:
                    self.replay_startup(records, Path(tmp))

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

    def test_coupled_r334x_correction_lowers_energy_on_the_two_serialized_inputs(self):
        records = RECORDS.parent / "CXCR4_R334X-41001"
        before = json.loads((records / "stage-10-cpu-readback.json").read_bytes())
        after = json.loads((records / "cpu-readback.json").read_bytes())
        with lzma.open(records / "stage-10.inpcrd.xz", "rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        self.assertEqual(before["stages"][:-1], after["stages"][:11])
        self.assertEqual(before["stages"][-1]["restart_sha256"], digest)
        self.assertEqual(after["stages"][10]["restart_sha256"], digest)
        self.assertEqual(after["topology_sha256"], before["topology_sha256"])
        for row in (before["stages"][-1], after["stages"][-1]):
            self.assertEqual(row["platform"], "CPU")
            self.assertTrue(row["checkpoint_measurement_only"])
            self.assertEqual(row["restraint_k"], 0)
        self.assertGreater(after["stages"][11]["hydrated_atom_relaxation"]["selected_fraction"], 0.)
        self.assertLess(after["stages"][-1]["energy_after_kJ_mol"], before["stages"][-1]["energy_after_kJ_mol"])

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
