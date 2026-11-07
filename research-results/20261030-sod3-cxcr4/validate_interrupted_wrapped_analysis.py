#!/usr/bin/env python3
"""Kill wrapped offline analyses at controlled publication boundaries."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import select
import signal
import subprocess
import sys
import tempfile

import numpy as np

import validate_multiselection_offline_trr as reference
import validate_simultaneous_components as simultaneous

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROTOCOL = HERE / "gates/20261107/assembly-offline-v3/INTERRUPTED_WRAPPED_PROTOCOL.md"
PROBE = HERE / "offline_interrupt_probe.c"
STAGES = {"after-prepared-rename": b"P", "during-report-write": b"W", "after-report-link": b"L",
          "before-completed-rename": b"B", "after-completed-rename": b"C"}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def snapshot_tree(directory):
    result = {}
    for path in sorted(directory.rglob("*")):
        name = str(path.relative_to(directory))
        if path.is_symlink():
            raise ValueError("unexpected symlink in analysis directory")
        if path.is_dir():
            result[name] = {"kind": "directory"}
        elif path.is_file():
            result[name] = {"kind": "file", "size": path.stat().st_size, "sha256": sha(path)}
        else:
            raise ValueError("unexpected file type in analysis directory")
    return result


def interrupt(command, stage, directory, probe, env, timeout=30):
    if stage not in STAGES:
        raise ValueError("unknown interruption stage")
    read_fd, write_fd = os.pipe()
    process = None
    try:
        child_env = {**env, "LD_PRELOAD": str(probe), "GUMOL_INTERRUPT_STAGE": stage,
                     "GUMOL_INTERRUPT_DIRECTORY": str(directory), "GUMOL_INTERRUPT_NOTIFY_FD": str(write_fd)}
        process = subprocess.Popen(command, env=child_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, pass_fds=(write_fd,))
        os.close(write_fd)
        write_fd = -1
        ready, _, _ = select.select([read_fd], [], [], timeout)
        if not ready:
            raise TimeoutError(f"process did not reach interruption stage {stage}")
        marker = os.read(read_fd, 1)
        if marker != STAGES[stage] or process.poll() is not None:
            raise RuntimeError(f"unexpected interruption marker or process exit for {stage}: {marker!r}")
        process.kill()
        stdout, stderr = process.communicate(timeout=10)
        if process.returncode != -signal.SIGKILL or stdout:
            raise ValueError("interrupted command did not terminate before producing a JSON result")
        return {"stage": stage, "marker": marker.decode("ascii"), "signal": "SIGKILL", "returncode": process.returncode,
                "stdout_bytes": len(stdout), "stderr_sha256": hashlib.sha256(stderr).hexdigest()}
    finally:
        os.close(read_fd)
        if write_fd >= 0:
            os.close(write_fd)
        if process is not None and process.poll() is None:
            process.kill()
            process.communicate()


def inspect_interrupted(stage, directory, baseline):
    record_path = directory / "record.json"
    if not record_path.is_file():
        raise ValueError("interrupted analysis lacks the expected prepared record")
    record = json.loads(record_path.read_text())
    expected_state = "completed" if stage == "after-completed-rename" else "prepared"
    if record.get("kind") != "offline-analysis" or record.get("state") != expected_state:
        raise ValueError("unexpected authoritative record state")
    report, temporary, record_temp = directory / "analysis.txt", directory / "analysis.txt.tmp", directory / "record.json.tmp"
    detail = {"authoritative_record_state": expected_state, "record_sha256": sha(record_path),
              "report_exists": report.exists(), "temporary_report_exists": temporary.exists(), "temporary_record_exists": record_temp.exists()}
    if stage == "after-prepared-rename":
        if report.exists() or temporary.exists() or record_temp.exists():
            raise ValueError("unexpected output after prepared-record rename")
    elif stage == "during-report-write":
        if report.exists() or not temporary.is_file() or record_temp.exists():
            raise ValueError("unexpected output during report write")
        prefix = temporary.read_bytes()
        if not prefix or len(prefix) >= len(baseline) or not baseline.startswith(prefix) or b"# gumol analysis end" in prefix:
            raise ValueError("interrupted report is not a strict unfinalized baseline prefix")
        detail["temporary_report_prefix_bytes"] = len(prefix)
    elif stage == "after-report-link":
        if not report.is_file() or not temporary.is_file() or record_temp.exists() or report.read_bytes() != baseline or temporary.read_bytes() != baseline:
            raise ValueError("unexpected files after report publication")
        if (report.stat().st_dev, report.stat().st_ino) != (temporary.stat().st_dev, temporary.stat().st_ino):
            raise ValueError("published report and temporary file are not the same hard link")
        detail["report_and_temporary_are_hard_links"] = True
    elif stage == "before-completed-rename":
        if not report.is_file() or temporary.exists() or not record_temp.is_file() or report.read_bytes() != baseline:
            raise ValueError("unexpected files before completed-record rename")
        pending = json.loads(record_temp.read_text())
        if pending.get("state") != "completed" or pending.get("report", {}).get("sha256") != hashlib.sha256(baseline).hexdigest():
            raise ValueError("temporary completed record does not match the report")
        detail["temporary_record_state"] = pending["state"]
    elif stage == "after-completed-rename":
        if not report.is_file() or temporary.exists() or record_temp.exists() or report.read_bytes() != baseline:
            raise ValueError("unexpected files after completed-record rename")
        if record.get("report", {}).get("sha256") != hashlib.sha256(baseline).hexdigest():
            raise ValueError("completed record does not match the report")
    else:
        raise ValueError("unknown interruption stage")
    return detail


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new directory for retained artifacts")
    args = parser.parse_args()
    env = {**os.environ, **reference.THREADS}
    for key in ("LD_PRELOAD", "LD_LIBRARY_PATH", "LD_AUDIT", "LD_DEBUG", "GUMOL_INTERRUPT_STAGE", "GUMOL_INTERRUPT_DIRECTORY", "GUMOL_INTERRUPT_NOTIFY_FD"):
        env.pop(key, None)
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_sha, gmx_sha = sha(gumol), sha(gmx)
    sources = [PROTOCOL, PROBE, Path(__file__).resolve(), Path(simultaneous.__file__).resolve(), simultaneous.FIXTURE, simultaneous.PROTOCOL,
               Path(simultaneous.multiaxis.__file__).resolve(), Path(reference.__file__).resolve(), Path(reference.precision.__file__).resolve(), Path(reference.pinned.__file__).resolve(), Path(reference.earlier.__file__).resolve(), reference.earlier.ENVIRONMENT,
               ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "src/run_record.rs", ROOT / "src/run_record/diagnostic.rs", ROOT / "src/run_record/diagnostic/offline.rs", ROOT / "src/run_record/diagnostic/offline_assembly.rs",
               ROOT / "gumol-input/src/verified_amber.rs", ROOT / "gumol-core/src/sys/config/cells.rs", ROOT / "gumol-core/src/sys/chfl.rs", ROOT / "gumol-sim/src/analysis/mod.rs", ROOT / "gumol-sim/src/analysis/assembly.rs", ROOT / "gumol-sim/src/analysis/reconstruct.rs", ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "gumol-sim/src/analysis/geometry.rs", ROOT / "gumol-sim/src/output/analysis.rs"]
    source_hashes = {str(path.relative_to(ROOT)): sha(path) for path in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        probe = base / "interrupt-probe.so"
        compile_command = ["gcc", "-shared", "-fPIC", "-O2", "-Wall", "-Wextra", "-Werror", str(PROBE), "-o", str(probe), "-ldl"]
        compiled = subprocess.run(compile_command, capture_output=True, text=True)
        if compiled.returncode:
            raise RuntimeError(f"cannot compile interruption interposer: {compiled.stderr}")
        probe_sha = sha(probe)
        commands, logs = [], {}

        def run(command, *, expected_success=True, message=None):
            commands.append([str(item) for item in command])
            process = subprocess.run(command, cwd=base, env=env, capture_output=True, text=True, errors="replace")
            path = base / f"command-{len(commands):02d}.log"
            path.write_text(process.stdout + "\n" + process.stderr)
            logs[path.name] = sha(path)
            try:
                result = json.loads(process.stdout)
            except json.JSONDecodeError as error:
                raise ValueError(f"command did not return one JSON result: {command}") from error
            if (process.returncode == 0) != expected_success or (message and message not in result.get("message", "")):
                raise RuntimeError(f"unexpected command outcome ({process.returncode}): {command}\n{process.stdout}\n{process.stderr}")
            if expected_success and result.get("status") not in ("ok", "passed"):
                raise ValueError("success command returned unexpected status")
            if not expected_success and (process.returncode != 3 or result.get("status") != "error"):
                raise ValueError("failure did not follow the CLI JSON error contract")
            return result, process.returncode

        positive_dir = base / "positive"
        positive, _ = run([sys.executable, str(Path(simultaneous.__file__).resolve()), "--gumol", str(gumol), "--gmx", str(gmx), "--work-dir", str(positive_dir)])
        if positive["status"] != "passed" or not all(item["status"] == "passed" for item in positive["component_crossings"]["components"]):
            raise ValueError("wrapped multiaxis source fixture did not pass")
        positive_file = base / "positive-control.json"
        positive_file.write_text(json.dumps(positive, indent=2, allow_nan=False) + "\n")
        work = positive_dir / "validation"
        attempt, selections, policy = work / "wrapped", work / "selections.toml", work / "policy.json"
        source_record, capture, trajectory = attempt / "record.json", attempt / "capture.json", attempt / "outputs/segment.trr"
        source_sha, selections_sha, policy_sha = sha(source_record), sha(selections), sha(policy)
        protected = {str(path.relative_to(base)): sha(path) for path in (source_record, capture, trajectory, selections, policy)}

        def analyze(output):
            return [str(gumol), "offline-analysis", "--attempt", str(attempt), "--selections", str(selections),
                    "--assembly-policy", str(policy), "--output", str(output), "--record-sha256", source_sha,
                    "--selections-sha256", selections_sha, "--assembly-policy-sha256", policy_sha]

        def verify(output, record_pin=None):
            command = [str(gumol), "verify-offline-analysis", "--analysis", str(output), "--record-sha256", source_sha,
                       "--selections-sha256", selections_sha, "--assembly-policy-sha256", policy_sha]
            if record_pin is not None:
                command.extend(["--analysis-record-sha256", record_pin])
            return command

        def verify_completed(output):
            record_sha = sha(output / "record.json")
            verified, _ = run(verify(output, record_sha))
            keys = ("source_record_digest_matched", "selections_digest_matched", "assembly_policy_digest_matched", "analysis_record_digest_matched")
            if not all(verified["detail"].get(key) is True for key in keys):
                raise ValueError("completed analysis did not match all pins")
            return record_sha

        baseline_dir = base / "baseline"
        run(analyze(baseline_dir))
        baseline_record = verify_completed(baseline_dir)
        baseline = (baseline_dir / "analysis.txt").read_bytes()
        if not baseline.endswith(b"# gumol analysis end\n"):
            raise ValueError("baseline report is incomplete")
        baseline_sha = hashlib.sha256(baseline).hexdigest()
        baseline_tree = snapshot_tree(baseline_dir)
        outcomes = []
        for stage in STAGES:
            output = base / f"interrupted-{stage}"
            command = analyze(output)
            commands.append(command)
            outcome = interrupt(command, stage, output, probe, env)
            if not output.is_dir():
                raise ValueError("interrupted analysis directory is absent")
            outcome.update(inspect_interrupted(stage, output, baseline))
            interrupted_snapshot = snapshot_tree(output)
            if stage == "after-completed-rename":
                outcome["verification_record_sha256"] = verify_completed(output)
                outcome["verification"] = "passed"
            else:
                rejected, code = run(verify(output), expected_success=False, message="expected a completed supported offline analysis record")
                outcome["verification"] = "rejected"
                outcome["verification_exit_code"] = code
                outcome["verification_message"] = rejected["message"]
            if snapshot_tree(output) != interrupted_snapshot:
                raise ValueError("verification modified the interrupted directory")
            rejected, code = run(analyze(output), expected_success=False)
            if snapshot_tree(output) != interrupted_snapshot:
                raise ValueError("same-directory retry modified an existing analysis")
            outcome["same_directory_retry"] = {"rejected": True, "exit_code": code, "message": rejected["message"]}
            retry = base / f"retry-{stage}"
            run(analyze(retry))
            retry_record = verify_completed(retry)
            if (retry / "analysis.txt").read_bytes() != baseline:
                raise ValueError("fresh retry report differs from the uninterrupted baseline")
            outcome["fresh_retry"] = {"verification": "passed", "record_sha256": retry_record,
                                       "report_sha256": sha(retry / "analysis.txt"), "matches_baseline": True}
            outcome["interrupted_files"] = interrupted_snapshot
            outcomes.append(outcome)
        if sha(probe) != probe_sha or snapshot_tree(baseline_dir) != baseline_tree or any(sha(base / name) != value for name, value in protected.items()):
            raise ValueError("source, baseline or interposer changed during the test")
        return {"positive_control_status": positive["status"], "positive_control_json_sha256": sha(positive_file),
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
        with tempfile.TemporaryDirectory(prefix="gumol-interrupted-wrapped-") as temporary:
            outcome = evaluate(Path(temporary) / "fixture")
    if sha(gumol) != gumol_sha or sha(gmx) != gmx_sha or any(sha(ROOT / name) != value for name, value in source_hashes.items()):
        raise ValueError("source or executable changed during interruption checks")
    result = {"schema_version": 1, "status": "passed", "purpose": "controlled SIGKILL interruption and fresh retry of wrapped offline analysis",
              "input_sha256": source_hashes, "gumol_executable_sha256": gumol_sha, "gromacs_launcher_sha256": gmx_sha,
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "python_version": sys.version.split()[0], "numpy_version": np.__version__, "execution_environment": reference.THREADS,
              "temporary_artifact_directory": retained, "result": outcome,
              "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_interrupted_wrapped_analysis.py", "--gumol", "target/release/gumol", "--gmx", "PATH_TO_PINNED_GMX_D"],
              "limitations": "Controlled Linux SIGKILL with test-only interposition and a forced short write on this filesystem. Not power-loss, filesystem durability, concurrency, authentication, resume or study validation."}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
