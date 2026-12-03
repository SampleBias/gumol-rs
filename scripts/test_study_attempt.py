"""Phase 5 recovery, provenance and local publication regressions."""
import contextlib
import errno
import json
import os
from pathlib import Path
import signal
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import unittest
from unittest.mock import patch

import study_attempt as runner
import study_backup as backup
from phase5_membrane_preflight import MEMBRANES, preflight
from phase5_recovery_probe import probe, read_core_rmsd

ROOT = Path(__file__).resolve().parents[1]
WORKER = Path(os.environ.get("PHASE5_WORKER", ROOT/"target/release/examples/study_segment")).resolve()
FIXTURE = ROOT/"tests/data/phase5-recovery/water.tar.xz"


class StudyAttemptTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        with tarfile.open(FIXTURE) as archive:
            files = {"study":"water.toml","matrix":"matrix.csv","topology":"tip3p.prmtop",
                     "coordinates":"water.inpcrd","selections":"water-selection.txt"}
            for name in files.values():
                (self.base/name).write_bytes(archive.extractfile(name).read())
        self.spec = {"version":1,"purpose":"engineering","profile":runner.PROFILE,"stage":"screen",
                     "protein":"recovery_water","condition":"physiologic","replicate_seed":1,
                     "temperature_k":303.15,"ensemble":"nvt","backend":"cpu","frame_every":1,
                     "total_steps":12,"wall_seconds":90,"address_space_mib":4096,"file_limit_mib":128,
                     "worker_sha256":runner.sha(WORKER),"inputs":{
                         role:{"path":n,"sha256":runner.sha(self.base/n)} for role,n in files.items()}}
        self.spec_file = self.base/"spec.json"

    def arguments(self, name, end, parent=None):
        from argparse import Namespace
        self.spec_file.write_bytes(runner.canonical(self.spec))
        return Namespace(attempt=self.base/name, worker=WORKER, spec=self.spec_file,
                         spec_sha256=runner.sha(self.spec_file), end=end, parent=parent,
                         parent_sha256=runner.sha(parent/"attempt.json") if parent else None)

    def test_target_host_binds_controls_and_requires_device(self):
        self.spec["target_host"] = "rtx-pro-6000"
        with self.assertRaisesRegex(ValueError, "unsupported attempt specification"):
            runner.check_spec(self.spec)
        self.spec["version"] = 2
        with self.assertRaisesRegex(ValueError, "requires.*strict-GPU"):
            runner.check_spec(self.spec)
        self.spec["backend"] = "strict-gpu"
        with patch.dict(self.spec, target_host="other"):
            with self.assertRaisesRegex(ValueError, "target host"):
                runner.check_spec(self.spec)
        args = self.arguments("bound-host", 1)
        with patch.dict(os.environ, CUDA_VISIBLE_DEVICES="-1"):
            with self.assertRaisesRegex(ValueError, "native segment failed"):
                runner.run(args)
        self.assertEqual(runner.read(args.attempt/"control.json")["target_host"], "rtx-pro-6000")
        record = runner.read(args.attempt/"attempt.json")
        self.assertEqual(record["host"]["rayon_threads"], 4)
        self.assertEqual(record["state"], "failed")
        self.assertFalse((args.attempt/"checkpoint.json").exists())

    def test_membrane_spec_binds_conditioned_seed_and_selection(self):
        label = "CXCR4_E343D-41002"
        self.spec["protein"] = "CXCR4_E343D"
        startup = runner.read(MEMBRANES / "conditioned" / label / "cpu-startup.json")
        inputs = self.spec["inputs"]
        inputs["coordinates"]["sha256"] = startup["coordinate_sha256"]
        inputs["topology"]["sha256"] = startup["topology_sha256"]
        with tarfile.open(MEMBRANES / "E343D.tar.xz") as package:
            build = json.load(package.extractfile(f"{label}/build.json"))
        inputs["selections"]["sha256"] = build["files_sha256"]["tm-amber-indices.txt"]
        self.spec_file.write_bytes(runner.canonical(self.spec))
        checked = preflight(self.spec_file, 41002)
        self.assertEqual(checked["spec_sha256"], runner.sha(self.spec_file))
        self.assertEqual(checked["model"], label)
        with self.assertRaisesRegex(ValueError, "coordinates hash differs"):
            preflight(self.spec_file, 41001)
        for role, pin in (("coordinates", build["files_sha256"]["system.inpcrd"]),
                          ("selections", "0"*64), ("topology", "0"*64)):
            with self.subTest(role=role), patch.dict(inputs[role], sha256=pin):
                self.spec_file.write_bytes(runner.canonical(self.spec))
                with self.assertRaisesRegex(ValueError, f"{role} hash differs"):
                    preflight(self.spec_file, 41002)

    def test_approved_matrix_and_distinct_streams(self):
        rows = runner.matrix(WORKER, ROOT/"examples/study_panel_draft.toml", runner.DEFAULT_MATRIX)
        self.assertEqual((len(rows), sum(r["stage"]=="pilot" for r in rows)), (96,16))
        self.assertEqual(len({r[k] for r in rows for k in ("velocity_seed","thermostat_seed","barostat_seed")}), 288)
        self.assertEqual((rows[0]["velocity_seed"],rows[0]["thermostat_seed"]), (1707244460,994041257))
        changed = self.base/"changed.csv"
        changed.write_bytes(runner.DEFAULT_MATRIX.read_bytes().replace(b"1707244460", b"1707244459",1))
        with self.assertRaisesRegex(ValueError, "seed differs"):
            runner.matrix(WORKER, ROOT/"examples/study_panel_draft.toml", changed)

    def test_checkpoint_lineage_exact_replay_and_local_restore(self):
        args = self.arguments("unused", 4)
        result = probe(WORKER,self.spec_file,args.spec_sha256,[4,7],self.base/"live",self.base/"backup")
        self.assertTrue(result["passed"])
        self.assertTrue(result["backup_integrity"]["run_complete"])
        self.assertEqual(result["backup_integrity"]["terminal_record_sha256"], result["segment_pins"][-1])
        roots = [self.base/"live"/f"segment-{i}" for i in range(1,4)]
        for path in roots:
            timing = runner.read(path / "native.json")["timing_seconds"]
            self.assertEqual(set(timing), {"setup", "step_loop", "finalize"})
            self.assertTrue(all(seconds > 0 for seconds in timing.values()))
            self.assertLessEqual(sum(timing.values()), runner.read(path / "attempt.json")["resource_use"]["wall_seconds"])
        with self.assertRaises(ValueError):
            runner.chain(roots[1:], result["segment_pins"][-1], WORKER)
        with self.assertRaises(ValueError):
            runner.chain([roots[0],roots[2]], result["segment_pins"][-1], WORKER)
        (roots[0]/"segment.trr").write_bytes(b"partial trajectory")
        with self.assertRaisesRegex(ValueError, "artifact identity"):
            runner.chain(roots, result["segment_pins"][-1], WORKER)
        restored = [self.base/"live"/"restore"/r.name for r in roots]
        self.assertTrue(runner.chain(restored,result["segment_pins"][-1],WORKER)["run_complete"])

    def test_portable_backup_verifies_without_worker_and_restores_pinned_chain(self):
        first = self.arguments("first", 4)
        prefix_pin = runner.run(first)["attempt_sha256"]
        second = self.arguments("second", 12, first.attempt)
        terminal_pin = runner.run(second)["attempt_sha256"]
        prefix = self.base / "prefix"
        archive = self.base / "archive"
        with patch("study_attempt.subprocess.run", side_effect=AssertionError("unexpected worker execution")):
            self.assertFalse(backup.copy_chain([first.attempt], prefix, prefix_pin)["run_complete"])
            self.assertFalse(backup.verify_backup(prefix, prefix_pin)["run_complete"])
            receipt = backup.copy_chain([first.attempt, second.attempt], archive, terminal_pin)
            self.assertEqual(backup.verify_backup(archive, terminal_pin), receipt)
        restored = self.base / "restored"
        cli = [sys.executable, "-B", ROOT / "scripts/study_backup.py", "restore", archive]
        bad = subprocess.run([*cli, restored, "--record-sha256", prefix_pin], capture_output=True)
        self.assertNotEqual(bad.returncode, 0)
        self.assertEqual(json.loads(bad.stdout)["status"], "error")
        self.assertFalse(restored.exists())
        self.assertEqual(json.loads(subprocess.check_output([*cli, restored, "--record-sha256", terminal_pin])), receipt)
        self.assertTrue(runner.chain([restored/"segment-1", restored/"segment-2"], terminal_pin, WORKER)["run_complete"])
        with self.assertRaises(FileExistsError):
            backup.copy_chain([first.attempt], restored, prefix_pin)
        alias = self.base / "existing-link"
        alias.symlink_to(self.base / "absent", target_is_directory=True)
        with self.assertRaises(FileExistsError):
            backup.copy_chain([first.attempt], alias, prefix_pin)
        self.assertFalse((self.base / "absent").exists())
        with self.assertRaisesRegex(ValueError, "source and destination"):
            backup.copy_chain([first.attempt], first.attempt/"nested", prefix_pin)
        (archive / "segment-1" / "surplus").touch()
        with self.assertRaisesRegex(ValueError, "unexpected backup segment contents"):
            backup.verify_backup(archive, terminal_pin)
        (archive / "segment-1" / "surplus").unlink()
        trajectory = archive / "segment-2" / "segment.trr"
        trajectory.chmod(0o600)
        trajectory.write_bytes(b"partial")
        with self.assertRaisesRegex(ValueError, "artifact identity mismatch"):
            backup.verify_backup(archive, terminal_pin)

    def test_portable_backup_keeps_partial_copies_unpublished(self):
        first = self.arguments("first", 4)
        pin = runner.run(first)["attempt_sha256"]
        destination = self.base / "failed-copy"
        with patch("study_backup.sync_dir", side_effect=[None, OSError(errno.EIO, "simulated sync failure")]):
            with self.assertRaises(OSError):
                backup.copy_chain([first.attempt], destination, pin)
        self.assertFalse((destination / "chain.json").exists())
        with self.assertRaises(FileNotFoundError):
            backup.verify_backup(destination, pin)
        second = self.arguments("second", 12, first.attempt)
        end_pin = runner.run(second)["attempt_sha256"]
        incomplete = self.base / "missing-parent"
        with self.assertRaisesRegex(ValueError, "missing initial segment"):
            backup.copy_chain([second.attempt], incomplete, end_pin)
        self.assertFalse((incomplete / "chain.json").exists())

    def test_replay_from_restored_inputs_with_original_sources_removed(self):
        args=self.arguments("first",6)
        source=runner.run(args)
        child=self.arguments("second",12,args.attempt)
        continuation=runner.run(child)
        for item in self.spec["inputs"].values():
            (self.base/item["path"]).unlink()
        from argparse import Namespace
        for label,original,receipt,parent,parent_pin in (("replay1",args.attempt,source,None,None),
                ("replay2",child.attempt,continuation,args.attempt,source["attempt_sha256"])):
            result=runner.replay(Namespace(worker=WORKER,original=original,attempt=self.base/label,
                record_sha256=receipt["attempt_sha256"],parent=parent,parent_sha256=parent_pin))
            self.assertTrue(all(result["byte_identical"].values()))

    def test_pressure_state_across_and_between_proposals(self):
        self.spec.update(ensemble="npt", total_steps=128)
        args = self.arguments("unused",4)
        result = probe(WORKER,self.spec_file,args.spec_sha256,[4,9],self.base/"npt",self.base/"backup")
        self.assertTrue(result["passed"])
        self.assertGreater(result["pressure_accepted"],0)
        self.assertGreater(result["pressure_rejected"],0)

    def test_two_fs_recovery_checks_physical_time_and_relaxation(self):
        self.spec.update(profile=runner.NVT_2FS_PROFILE, frame_every=3, temperature_k=310.15)
        args = self.arguments("unused", 6)
        live = self.base / "two-fs"
        result = probe(WORKER, self.spec_file, args.spec_sha256, [3, 9], live, self.base / "backup")
        self.assertTrue(result["passed"])
        self.assertEqual(result["native"]["time_fs"], 24)
        self.assertEqual(result["native"]["frames"], 4)
        last = live / "segment-3"
        samples = [json.loads(line) for line in (last / "samples.jsonl").read_text().splitlines()]
        self.assertEqual([row["time_fs"] for row in samples], [20, 22, 24])
        frame_check = [WORKER, "frames", last / "segment.trr", "9", "12", "3", "342"]
        self.assertNotEqual(subprocess.run(frame_check, capture_output=True).returncode, 0)
        envelope = runner.read(last / "checkpoint.json")
        state = json.loads(envelope["payload"])
        self.assertEqual(state["integrator"]["timestep_bits"], "4000000000000000")
        self.assertEqual(state["thermostat"]["tau_bits"], "4049000000000000")  # 50 steps
        state["thermostat"]["tau_bits"] = "4059000000000000"  # 100 steps
        envelope["payload"] = json.dumps(state)
        envelope["sha256"] = runner.digest(envelope["payload"].encode())
        invalid = self.base / "wrong-relaxation.json"
        invalid.write_bytes(runner.canonical(envelope))
        with self.assertRaisesRegex(ValueError, "CSVR relaxation"):
            runner.checkpoint_boundary(invalid, self.spec, result["native"], 12)

    @unittest.skipUnless(os.environ.get("PHASE5_RMSD_READER"), "set PHASE5_RMSD_READER to the native reader")
    def test_rmsd_readback_uses_native_timestep_not_cadence(self):
        self.spec.update(profile=runner.NVT_2FS_PROFILE, frame_every=4, total_steps=8, temperature_k=310.15)
        # Use the noncollinear atoms of the first TIP3P molecule. The usual
        # water recovery fixture only carries a human-readable selection label.
        selection = self.spec["inputs"]["selections"]
        selection_path = self.base / selection["path"]
        selection_path.write_text("1\n2\n3\n")
        selection["sha256"] = runner.sha(selection_path)
        args = self.arguments("rmsd-two-fs", 8)
        runner.run(args)
        reader = Path(os.environ["PHASE5_RMSD_READER"]).resolve(strict=True)
        old_call = subprocess.run([reader, "4", "4", args.attempt], capture_output=True, text=True)
        self.assertNotEqual(old_call.returncode, 0)
        self.assertIn("unsupported frame schedule", old_call.stderr)
        frames = read_core_rmsd(reader, args.attempt)["frames"]
        self.assertEqual([frame["step"] for frame in frames], [4, 8])
        for frame, expected_ps in zip(frames, (0.008, 0.016), strict=True):
            self.assertAlmostEqual(frame["time_ps"], expected_ps, places=8)
            self.assertTrue(0 <= frame["rmsd_angstrom"] < float("inf"))

    def test_two_fs_profile_rejects_pressure_and_one_fs_parent(self):
        first = self.arguments("one-fs", 4)
        runner.run(first)
        self.spec.update(profile=runner.NVT_2FS_PROFILE)
        continuation = self.arguments("changed-profile", 8, first.attempt)
        with self.assertRaisesRegex(ValueError, "parent|specification"):
            runner.run(continuation)
        self.spec.update(ensemble="npt")
        with self.assertRaisesRegex(ValueError, "requires fixed-cell NVT"):
            runner.check_spec(self.spec)

    def test_resume_from_backup_after_all_source_paths_are_removed(self):
        self.spec.update(profile=runner.NVT_2FS_PROFILE, frame_every=2)
        full = self.arguments("full", 12)
        runner.run(full)
        first = self.arguments("first", 4)
        parent_pin = runner.run(first)["attempt_sha256"]
        backup = self.base / "backup"
        shutil.copytree(first.attempt, backup)
        shutil.rmtree(first.attempt)
        self.spec_file.unlink()
        for item in self.spec["inputs"].values():
            (self.base / item["path"]).unlink()

        child = self.base / "continued"
        command = [sys.executable, "-B", runner.__file__, "resume", WORKER, backup, child,
                   "--end", "12", "--parent-sha256"]
        invalid = subprocess.run([*command, "0" * 64], capture_output=True)
        self.assertNotEqual(invalid.returncode, 0)
        self.assertFalse(child.exists())
        result = json.loads(subprocess.check_output([*command, parent_pin]))
        self.assertEqual((result["start"], result["end"]), (4, 12))
        self.assertTrue(runner.chain([backup, child], result["attempt_sha256"], WORKER)["run_complete"])
        self.assertEqual(runner.sha(child / "checkpoint.json"), runner.sha(full.attempt / "checkpoint.json"))
        for name in ("samples.jsonl", "segment.trr"):
            self.assertEqual((backup / name).read_bytes() + (child / name).read_bytes(),
                             (full.attempt / name).read_bytes())

    def test_snapshot_uses_copied_bytes_after_source_replacement_and_restoration(self):
        source = self.base/"water.inpcrd"
        original = source.read_bytes()
        attempt = self.arguments("one",2)
        execute = runner.execute
        def replace(*args):
            source.rename(self.base/"saved")
            source.write_bytes(b"changed during execution")
            try:
                self.assertEqual((attempt.attempt/"system.inpcrd").read_bytes(),original)
                return execute(*args)
            finally:
                os.replace(self.base/"saved",source)
        with patch.object(runner,"execute",side_effect=replace):
            result = runner.run(attempt)
        self.assertEqual(source.read_bytes(),original)
        self.assertEqual(runner.verify(attempt.attempt,result["attempt_sha256"],WORKER)["end"],2)
        with self.assertRaises(FileExistsError):
            runner.run(attempt)
        source.write_bytes(b"changed before copy")
        bad = self.arguments("two",2)
        with self.assertRaisesRegex(ValueError,"snapshot checksum"):
            runner.run(bad)
        self.assertEqual(runner.failure(bad.attempt,runner.sha(bad.attempt/"attempt.json"))["state"],"failed")

    def test_truncated_parent_and_wrong_digest_prevent_resume(self):
        args = self.arguments("parent",4)
        result = runner.run(args)
        child = self.arguments("wrong-pin",8,args.attempt)
        child.parent_sha256 = "0"*64
        with self.assertRaisesRegex(ValueError,"supplied digest"):
            runner.run(child)
        (args.attempt/"checkpoint.json").write_bytes(b"truncated")
        with self.assertRaisesRegex(ValueError,"artifact identity"):
            runner.run(self.arguments("corrupt",8,args.attempt))
        self.assertFalse((self.base/"corrupt"/"segment.trr").exists())
        with self.assertRaises(ValueError):
            runner.verify(args.attempt,result["attempt_sha256"],WORKER)

    def test_valid_checkpoint_from_a_different_control_is_rejected(self):
        first=self.arguments("first",2)
        runner.run(first)
        self.spec["temperature_k"] = 320.0
        other = self.arguments("other",2)
        runner.run(other)
        with self.assertRaisesRegex(ValueError,"control binding differs"):
            runner.checkpoint_boundary(first.attempt/"checkpoint.json",self.spec,
                                       runner.read(other.attempt/"native.json"),2)

    def test_native_failure_and_retry_isolation(self):
        self.spec["backend"]="strict-gpu"
        args=self.arguments("gpu-request",2)
        # This fixture runs with the explicitly CPU-only worker built by the regression command.
        with self.assertRaisesRegex(ValueError,"native segment failed"):
            runner.run(args)
        failed=runner.read(args.attempt/"attempt.json")
        self.assertNotEqual(failed["resource_use"]["exit_code"],0)
        self.assertEqual(failed["state"],"failed")
        self.assertIn("stderr.log",failed["partial_files"])
        with self.assertRaises(ValueError):
            runner.verify(args.attempt,runner.sha(args.attempt/"attempt.json"),WORKER)
        self.spec["backend"]="cpu"
        self.assertEqual(runner.run(self.arguments("retry",2))["end"],2)
        self.assertEqual(runner.read(args.attempt/"attempt.json"),failed)

    def test_partial_output_and_final_sync_failure_remain_failed(self):
        args=self.arguments("truncated",2)
        execute=runner.execute
        def truncate(*arguments):
            usage=execute(*arguments)
            (args.attempt/"checkpoint.json").write_bytes(b'{}')
            return usage
        with patch.object(runner,"execute",side_effect=truncate), self.assertRaises(ValueError):
            runner.run(args)
        self.assertEqual(runner.read(args.attempt/"attempt.json")["state"],"failed")
        args=self.arguments("io",2)
        publish=runner.publish
        def fail_publish(path,value):
            if value.get("state")=="completed":
                raise OSError(errno.EIO,"injected final directory sync error")
            return publish(path,value)
        with patch.object(runner,"publish",side_effect=fail_publish), self.assertRaises(OSError):
            runner.run(args)
        self.assertEqual(runner.read(args.attempt/"attempt.json")["state"],"failed")
        # Inject a failed write and an actual sync exception around atomic publication.
        for method in ("replace","fsync"):
            record=self.base/f"old-{method}.json"
            publish(record,{"state":"running"})
            with patch.object(os,method,side_effect=OSError(errno.ENOSPC,"injected")), self.assertRaises(OSError):
                publish(record,{"state":"completed"})
            self.assertEqual(runner.read(record),{"state":"running"})

    def test_os_file_size_limit_and_native_timeout(self):
        self.spec.update(total_steps=5000, file_limit_mib=1)
        limited=self.arguments("file-limit",5000)
        with self.assertRaisesRegex(ValueError,"native segment failed"):
            runner.run(limited)
        record=runner.read(limited.attempt/"attempt.json")
        self.assertNotEqual(record["resource_use"]["exit_code"],0)
        self.assertLessEqual(record["partial_files"]["segment.trr"]["size"],1024**2)
        self.spec.update(file_limit_mib=128, wall_seconds=1)
        timeout=self.arguments("deadline",5000)
        with self.assertRaisesRegex(ValueError,"native segment failed"):
            runner.run(timeout)
        record=runner.read(timeout.attempt/"attempt.json")
        self.assertTrue(record["resource_use"]["timed_out"])
        self.assertEqual(runner.failure(timeout.attempt,runner.sha(timeout.attempt/"attempt.json"))["state"],"failed")

    def test_supervisor_interruption_preserves_incomplete_attempt(self):
        self.spec["total_steps"]=20000
        args=self.arguments("killed",20000)
        proc=subprocess.Popen([sys.executable,"-B",runner.__file__,"run",WORKER,self.spec_file,args.attempt,
                               "--spec-sha256",args.spec_sha256,"--end","20000"],start_new_session=True,
                              stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        try:
            deadline=time.monotonic()+15
            while not (args.attempt/"samples.jsonl").exists():
                if proc.poll() is not None or time.monotonic()>deadline:
                    self.fail("native process failed to enter propagation")
                time.sleep(.02)
            proc.kill()
            proc.wait(timeout=5)
            with self.assertRaises(BlockingIOError):
                runner.reconcile(args.attempt)
        finally:
            with contextlib.suppress(ProcessLookupError):
                os.killpg(proc.pid,signal.SIGKILL)
            proc.wait(timeout=5)
        deadline=time.monotonic()+5
        while True:
            try:
                receipt=runner.reconcile(args.attempt)
                break
            except BlockingIOError:
                if time.monotonic()>deadline:
                    raise
                time.sleep(.02)
        self.assertEqual(runner.failure(args.attempt,receipt["attempt_sha256"])["state"],"interrupted")
        with self.assertRaises(ValueError):
            runner.verify(args.attempt,receipt["attempt_sha256"],WORKER)


if __name__=="__main__":
    unittest.main()
