#!/usr/bin/env python3
"""Inject one filesystem failure per wrapped offline-analysis attempt."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

import validate_interrupted_wrapped_analysis as interrupted
import validate_multiselection_offline_trr as reference
import validate_simultaneous_components as simultaneous

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROTOCOL = HERE / "gates/20261107/assembly-offline-v3/WRAPPED_IO_FAILURE_PROTOCOL.md"
PROBE = HERE / "offline_io_failure_probe.c"
STAGES = {
    "prepared-write": (b"A", "ENOSPC", "missing"),
    "prepared-sync": (b"B", "EIO", "missing"),
    "prepared-rename": (b"C", "EIO", "missing"),
    "prepared-dir-sync": (b"D", "EIO", "prepared"),
    "selection-write": (b"E", "ENOSPC", "failed"),
    "trajectory-sync": (b"F", "EIO", "failed"),
    "report-write": (b"G", "ENOSPC", "failed"),
    "report-sync": (b"H", "EIO", "failed"),
    "report-link": (b"I", "EACCES", "failed"),
    "report-dir-sync": (b"J", "EIO", "failed"),
    "completed-write": (b"K", "ENOSPC", "prepared"),
    "completed-sync": (b"L", "EIO", "prepared"),
    "completed-rename": (b"M", "EIO", "prepared"),
    "completed-dir-sync": (b"N", "EIO", "completed"),
}
ERROR_TEXT = {"ENOSPC": "No space left on device", "EIO": "Input/output error", "EACCES": "Permission denied"}


def inject(command, stage, directory, probe, env, timeout=30):
    if stage not in STAGES:
        raise ValueError("unknown filesystem failure stage")
    read_fd, write_fd = os.pipe()
    process = None
    try:
        child_env = {**env, "LD_PRELOAD": str(probe), "GUMOL_IO_FAILURE_STAGE": stage,
                     "GUMOL_IO_FAILURE_DIRECTORY": str(directory), "GUMOL_IO_FAILURE_NOTIFY_FD": str(write_fd)}
        process = subprocess.Popen(command, env=child_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, pass_fds=(write_fd,))
        os.close(write_fd)
        write_fd = -1
        try:
            stdout, stderr = process.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            process.kill()
            process.communicate()
            raise TimeoutError(f"filesystem fault case timed out: {stage}")
        marker = os.read(read_fd, 2)
        expected_marker, error_name, _ = STAGES[stage]
        if marker != expected_marker:
            raise ValueError(f"fault was not injected exactly once for {stage}: {marker!r}")
        try:
            response = json.loads(stdout)
        except json.JSONDecodeError as error:
            raise ValueError(f"fault case did not return one JSON result: {stage}") from error
        if process.returncode != 3 or response.get("status") != "error":
            raise ValueError(f"fault case did not return the expected CLI error: {stage}")
        stderr_text = stderr.decode("utf-8", errors="replace")
        message = response.get("message", "")
        return {"stage": stage, "injected_errno": error_name, "marker": marker.decode("ascii"),
                "exit_code": process.returncode, "response": response,
                "original_error_visible_in_json": ERROR_TEXT[error_name] in message,
                "original_error_visible_in_stderr": ERROR_TEXT[error_name] in stderr_text,
                "stderr_sha256": hashlib.sha256(stderr).hexdigest(), "stderr": stderr_text}
    finally:
        os.close(read_fd)
        if write_fd >= 0:
            os.close(write_fd)
        if process is not None and process.poll() is None:
            process.kill()
            process.communicate()


def inspect_failure(stage, directory, baseline):
    if stage not in STAGES:
        raise ValueError("unknown filesystem failure stage")
    record_path, temporary_record = directory / "record.json", directory / "record.json.tmp"
    report, temporary_report = directory / "analysis.txt", directory / "analysis.txt.tmp"
    record = json.loads(record_path.read_text()) if record_path.is_file() else None
    state = record.get("state") if record is not None else "missing"
    if state != STAGES[stage][2] or (record is not None and record.get("kind") != "offline-analysis"):
        raise ValueError(f"unexpected authoritative record state at {stage}: {state}")
    if state == "failed" and (not record.get("failure") or record.get("report") is not None):
        raise ValueError("failed record is missing its error or claims a published report")
    expected_report = stage in ("report-dir-sync", "completed-write", "completed-sync", "completed-rename", "completed-dir-sync")
    if report.is_file() != expected_report:
        raise ValueError(f"unexpected published report at {stage}")
    if expected_report and report.read_bytes() != baseline:
        raise ValueError("published report differs from baseline")
    detail = {"authoritative_record_state": state, "record_sha256": interrupted.sha(record_path) if record is not None else None,
              "report_exists": report.exists(), "temporary_report_exists": temporary_report.exists(),
              "temporary_record_exists": temporary_record.exists()}
    if temporary_report.is_file():
        data = temporary_report.read_bytes()
        detail["temporary_report_size"] = len(data)
        detail["temporary_report_has_finalization_marker"] = b"# gumol analysis end\n" in data
    if stage in ("report-sync", "report-link"):
        if not temporary_report.is_file() or temporary_report.read_bytes() != baseline:
            raise ValueError("finalized temporary report differs from baseline")
    if stage in ("prepared-sync", "prepared-rename", "completed-sync", "completed-rename"):
        if not temporary_record.is_file():
            raise ValueError("expected temporary record is missing")
        pending = json.loads(temporary_record.read_text())
        expected_pending = "completed" if stage.startswith("completed-") else "prepared"
        if pending.get("state") != expected_pending:
            raise ValueError("temporary record has unexpected state")
        detail["temporary_record_state"] = expected_pending
    if state == "completed":
        if record.get("report", {}).get("sha256") != hashlib.sha256(baseline).hexdigest():
            raise ValueError("completed record report identity differs")
    return detail


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new directory for retained artifacts")
    args = parser.parse_args()
    env = {**os.environ, **reference.THREADS}
    for key in ("LD_PRELOAD", "LD_LIBRARY_PATH", "LD_AUDIT", "LD_DEBUG", "GUMOL_IO_FAILURE_STAGE", "GUMOL_IO_FAILURE_DIRECTORY", "GUMOL_IO_FAILURE_NOTIFY_FD"):
        env.pop(key, None)
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_sha, gmx_sha = interrupted.sha(gumol), interrupted.sha(gmx)
    sources = [PROTOCOL, PROBE, Path(__file__).resolve(), Path(interrupted.__file__).resolve(), Path(simultaneous.__file__).resolve(), simultaneous.FIXTURE, simultaneous.PROTOCOL,
               Path(simultaneous.multiaxis.__file__).resolve(), Path(reference.__file__).resolve(), Path(reference.precision.__file__).resolve(), Path(reference.pinned.__file__).resolve(), Path(reference.earlier.__file__).resolve(), reference.earlier.ENVIRONMENT,
               ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "src/run_record.rs", ROOT / "src/run_record/diagnostic.rs", ROOT / "src/run_record/diagnostic/offline.rs", ROOT / "src/run_record/diagnostic/offline_assembly.rs",
               ROOT / "gumol-input/src/verified_amber.rs", ROOT / "gumol-core/src/sys/config/cells.rs", ROOT / "gumol-core/src/sys/chfl.rs", ROOT / "gumol-sim/src/analysis/mod.rs", ROOT / "gumol-sim/src/analysis/assembly.rs", ROOT / "gumol-sim/src/analysis/reconstruct.rs", ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "gumol-sim/src/analysis/geometry.rs", ROOT / "gumol-sim/src/output/analysis.rs"]
    source_hashes = {str(path.relative_to(ROOT)): interrupted.sha(path) for path in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        probe = base / "io-failure-probe.so"
        compile_command = ["gcc", "-shared", "-fPIC", "-O2", "-Wall", "-Wextra", "-Werror", str(PROBE), "-o", str(probe), "-ldl"]
        compiled = subprocess.run(compile_command, capture_output=True, text=True)
        if compiled.returncode:
            raise RuntimeError(f"cannot compile filesystem-failure interposer: {compiled.stderr}")
        probe_sha = interrupted.sha(probe)
        commands, logs = [], {}

        def run(command, *, expected_success=True):
            commands.append([str(item) for item in command])
            process = subprocess.run(command, cwd=base, env=env, capture_output=True, text=True, errors="replace")
            path = base / f"command-{len(commands):02d}.log"
            path.write_text(process.stdout + "\n" + process.stderr)
            logs[path.name] = interrupted.sha(path)
            try:
                result = json.loads(process.stdout)
            except json.JSONDecodeError as error:
                raise ValueError(f"command did not return one JSON result: {command}") from error
            if (process.returncode == 0) != expected_success:
                raise RuntimeError(f"unexpected command outcome ({process.returncode}): {command}\n{process.stdout}\n{process.stderr}")
            if expected_success and result.get("status") not in ("ok", "passed"):
                raise ValueError("success command returned unexpected status")
            if not expected_success and (process.returncode != 3 or result.get("status") != "error"):
                raise ValueError("failure did not follow the CLI JSON error contract")
            return result, process.returncode

        positive_dir = base / "positive"
        positive, _ = run([sys.executable, str(Path(simultaneous.__file__).resolve()), "--gumol", str(gumol), "--gmx", str(gmx), "--work-dir", str(positive_dir)])
        if positive["status"] != "passed" or not all(item["status"] == "passed" for item in positive["component_crossings"]["components"]):
            raise ValueError("wrapped multiaxis positive control did not pass")
        positive_file = base / "positive-control.json"
        positive_file.write_text(json.dumps(positive, indent=2, allow_nan=False) + "\n")
        work = positive_dir / "validation"
        attempt, selections, policy = work / "wrapped", work / "selections.toml", work / "policy.json"
        source_record, capture, trajectory = attempt / "record.json", attempt / "capture.json", attempt / "outputs/segment.trr"
        source_sha, selection_sha, policy_sha = interrupted.sha(source_record), interrupted.sha(selections), interrupted.sha(policy)
        protected = {str(path.relative_to(base)): interrupted.sha(path) for path in (source_record, capture, trajectory, selections, policy)}

        def analyze(output):
            return [str(gumol), "offline-analysis", "--attempt", str(attempt), "--selections", str(selections),
                    "--assembly-policy", str(policy), "--output", str(output), "--record-sha256", source_sha,
                    "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha]

        def verify(output, record_pin=None):
            command = [str(gumol), "verify-offline-analysis", "--analysis", str(output), "--record-sha256", source_sha,
                       "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha]
            if record_pin is not None:
                command.extend(["--analysis-record-sha256", record_pin])
            return command

        def verify_completed(output):
            digest = interrupted.sha(output / "record.json")
            verified, _ = run(verify(output, digest))
            keys = ("source_record_digest_matched", "selections_digest_matched", "assembly_policy_digest_matched", "analysis_record_digest_matched")
            if not all(verified["detail"].get(key) is True for key in keys):
                raise ValueError("completed analysis did not match all pins")
            return digest

        baseline_dir = base / "baseline"
        run(analyze(baseline_dir))
        baseline_record = verify_completed(baseline_dir)
        baseline = (baseline_dir / "analysis.txt").read_bytes()
        if not baseline.endswith(b"# gumol analysis end\n"):
            raise ValueError("baseline report is incomplete")
        baseline_sha = hashlib.sha256(baseline).hexdigest()
        baseline_tree = interrupted.snapshot_tree(baseline_dir)
        outcomes = []
        for stage in STAGES:
            output = base / f"fault-{stage}"
            command = analyze(output)
            commands.append(command)
            outcome = inject(command, stage, output, probe, env)
            if not outcome["original_error_visible_in_json"]:
                raise ValueError(f"injected operating-system error is missing from JSON for {stage}")
            if not output.is_dir():
                raise ValueError("faulted analysis directory is absent")
            outcome.update(inspect_failure(stage, output, baseline))
            snapshot = interrupted.snapshot_tree(output)
            if outcome["authoritative_record_state"] == "completed":
                outcome["verification_record_sha256"] = verify_completed(output)
                outcome["verification"] = "passed"
            else:
                rejected, code = run(verify(output), expected_success=False)
                outcome["verification"] = "rejected"
                outcome["verification_exit_code"] = code
                outcome["verification_message"] = rejected["message"]
            if interrupted.snapshot_tree(output) != snapshot:
                raise ValueError("verification modified faulted analysis files")
            rejected, code = run(analyze(output), expected_success=False)
            if interrupted.snapshot_tree(output) != snapshot:
                raise ValueError("same-directory retry modified faulted analysis files")
            outcome["same_directory_retry"] = {"rejected": True, "exit_code": code, "message": rejected["message"]}
            retry = base / f"retry-{stage}"
            run(analyze(retry))
            retry_record = verify_completed(retry)
            if (retry / "analysis.txt").read_bytes() != baseline:
                raise ValueError("fresh retry report differs from the uninterrupted baseline")
            outcome["fresh_retry"] = {"verification": "passed", "record_sha256": retry_record,
                                       "report_sha256": interrupted.sha(retry / "analysis.txt"), "matches_baseline": True}
            outcome["faulted_files"] = snapshot
            outcomes.append(outcome)
        if interrupted.sha(probe) != probe_sha or interrupted.snapshot_tree(baseline_dir) != baseline_tree or any(interrupted.sha(base / name) != value for name, value in protected.items()):
            raise ValueError("source, baseline or interposer changed during the test")
        return {"positive_control_status": positive["status"], "positive_control_json_sha256": interrupted.sha(positive_file),
                "positive_component_crossings": positive["component_crossings"], "source_artifact_sha256": protected,
                "baseline_record_sha256": baseline_record, "baseline_report_sha256": baseline_sha,
                "baseline_report_size": len(baseline), "interposer_sha256": probe_sha, "interposer_compile_command": compile_command,
                "gcc_version": subprocess.check_output(["gcc", "--version"], text=True).splitlines()[0],
                "stages": outcomes, "commands": commands, "command_log_sha256": logs,
                "gromacs_actual_binary_sha256": positive["gromacs_actual_binary_sha256"],
                "gromacs_library_sha256": positive["gromacs_library_sha256"], "gromacs_version": positive["gromacs_version"]}

    if args.work_dir:
        retained = str(args.work_dir.resolve())
        outcome = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-wrapped-io-failure-") as temporary:
            outcome = evaluate(Path(temporary) / "fixture")
    if interrupted.sha(gumol) != gumol_sha or interrupted.sha(gmx) != gmx_sha or any(interrupted.sha(ROOT / name) != value for name, value in source_hashes.items()):
        raise ValueError("source or executable changed during filesystem failure checks")
    result = {"schema_version": 1, "status": "passed", "purpose": "controlled filesystem errors and fresh retries of wrapped offline analysis",
              "input_sha256": source_hashes, "gumol_executable_sha256": gumol_sha, "gromacs_launcher_sha256": gmx_sha,
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "python_version": sys.version.split()[0], "numpy_version": np.__version__, "execution_environment": reference.THREADS,
              "temporary_artifact_directory": retained, "result": outcome,
              "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_wrapped_io_failures.py", "--gumol", "target/release/gumol", "--gmx", "PATH_TO_PINNED_GMX_D"],
              "limitations": "One injected syscall error at a time via Linux interposition on this filesystem; not a real full disk, power loss, concurrent-writer test, authenticated provenance or study validation."}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
