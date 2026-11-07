#!/usr/bin/env python3
"""Test narrowed concurrent-modification windows and residual races."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import select
import subprocess
import sys
import tempfile

import numpy as np
import validate_interrupted_wrapped_analysis as util
import validate_multiselection_offline_trr as reference
import validate_simultaneous_components as simultaneous

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROTOCOL = HERE / "gates/20261107/assembly-offline-v3/RECHECK_ISOLATION_PROTOCOL.md"
PROBE = HERE / "offline_recheck_probe.c"
MARKERS = {"analysis-report-write": b"W", "analysis-before-link": b"L", "verify-before-report-open": b"V", "analysis-before-completed-rename": b"C", "verify-before-stdout": b"S"}
CASES = {
    "analysis-report-write": ("source-record", "capture", "source-trr", "selection", "policy", "trajectory"),
    "analysis-before-link": ("source-record", "capture", "source-trr", "selection", "policy", "trajectory", "report"),
    "verify-before-report-open": ("source-record", "capture", "source-trr", "selection", "policy", "trajectory", "record", "report"),
    "analysis-before-completed-rename": ("source-record", "capture", "source-trr", "selection", "policy", "trajectory"),
    "verify-before-stdout": ("source-record", "capture", "source-trr", "selection", "policy", "trajectory"),
}


def mutation(data, kind):
    if not data:
        raise ValueError("cannot mutate an empty file")
    if kind in ("source-record", "capture", "record"):
        if data[-1:] != b"\n":
            raise ValueError("JSON mutation requires the expected trailing newline")
        return data[:-1] + b" "
    return data[:-1] + bytes([data[-1] ^ 1])


def paused_mutation(command, stage, directory, target, kind, probe, env, timeout=30):
    if stage not in MARKERS or kind not in CASES[stage]:
        raise ValueError("unknown mutation stage or target")
    notify_r, notify_w = os.pipe()
    resume_r, resume_w = os.pipe()
    process = None
    before = None
    try:
        child_env = {**env, "LD_PRELOAD": str(probe), "GUMOL_MUTATION_STAGE": stage,
                     "GUMOL_MUTATION_DIRECTORY": str(directory), "GUMOL_MUTATION_NOTIFY_FD": str(notify_w),
                     "GUMOL_MUTATION_RESUME_FD": str(resume_r)}
        process = subprocess.Popen(command, env=child_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, pass_fds=(notify_w, resume_r))
        os.close(notify_w)
        notify_w = -1
        os.close(resume_r)
        resume_r = -1
        ready, _, _ = select.select([notify_r], [], [], timeout)
        if not ready or os.read(notify_r, 1) != MARKERS[stage] or process.poll() is not None:
            raise RuntimeError(f"process did not reach the expected live boundary: {stage} {kind}")
        before = target.read_bytes()
        changed = mutation(before, kind)
        if len(changed) != len(before) or changed == before:
            raise ValueError("mutation must change bytes without changing length")
        target.write_bytes(changed)
        if target.read_bytes() != changed:
            raise ValueError("target mutation was not persisted")
        os.write(resume_w, b"R")
        os.close(resume_w)
        resume_w = -1
        stdout, stderr = process.communicate(timeout=timeout)
        try:
            response = json.loads(stdout)
        except json.JSONDecodeError as error:
            raise ValueError(f"mutation case did not return one JSON object: {stage} {kind}") from error
        if process.returncode not in (0, 3) or response.get("status") != ("ok" if process.returncode == 0 else "error"):
            raise ValueError(f"unexpected mutation outcome: {stage} {kind}: {process.returncode} {response}")
        return ({"stage": stage, "target": kind, "marker": MARKERS[stage].decode(),
                 "original_sha256": hashlib.sha256(before).hexdigest(), "mutated_sha256": hashlib.sha256(changed).hexdigest(),
                 "size": len(before), "exit_code": process.returncode, "response": response,
                 "stderr_sha256": hashlib.sha256(stderr).hexdigest(), "stderr": stderr.decode(errors="replace")}, before, changed)
    except Exception:
        if before is not None and target.exists():
            target.write_bytes(before)
        raise
    finally:
        for fd in (notify_r, notify_w, resume_r, resume_w):
            if fd >= 0:
                os.close(fd)
        if process is not None and process.poll() is None:
            process.kill()
            process.communicate()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new directory for retained artifacts")
    args = parser.parse_args()
    env = {**os.environ, **reference.THREADS}
    for key in tuple(env):
        if key.startswith("LD_") or key.startswith("GUMOL_MUTATION_"):
            env.pop(key)
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    binary_sha, gmx_sha = util.sha(gumol), util.sha(gmx)
    sources = [PROTOCOL, PROBE, Path(__file__).resolve(), Path(util.__file__).resolve(), Path(simultaneous.__file__).resolve(), simultaneous.FIXTURE, simultaneous.PROTOCOL,
               Path(simultaneous.multiaxis.__file__).resolve(), Path(reference.__file__).resolve(), Path(reference.precision.__file__).resolve(), Path(reference.pinned.__file__).resolve(), Path(reference.earlier.__file__).resolve(), reference.earlier.ENVIRONMENT,
               ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "src/run_record.rs", ROOT / "src/run_record/diagnostic.rs", ROOT / "src/run_record/diagnostic/offline.rs", ROOT / "src/run_record/diagnostic/offline_assembly.rs",
               ROOT / "gumol-input/src/verified_amber.rs", ROOT / "gumol-core/src/sys/config/cells.rs", ROOT / "gumol-core/src/sys/chfl.rs", ROOT / "gumol-sim/src/analysis/mod.rs", ROOT / "gumol-sim/src/analysis/assembly.rs", ROOT / "gumol-sim/src/analysis/reconstruct.rs", ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "gumol-sim/src/analysis/geometry.rs", ROOT / "gumol-sim/src/output/analysis.rs"]
    source_hashes = {str(path.relative_to(ROOT)): util.sha(path) for path in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        probe = base / "mutation-probe.so"
        compile_command = ["gcc", "-shared", "-fPIC", "-O2", "-Wall", "-Wextra", "-Werror", str(PROBE), "-o", str(probe), "-ldl"]
        subprocess.run(compile_command, check=True, capture_output=True)
        probe_sha = util.sha(probe)
        commands = []

        def run(command, expected=None):
            commands.append([str(x) for x in command])
            process = subprocess.run(command, cwd=base, env=env, capture_output=True, text=True, timeout=60, errors="replace")
            try:
                result = json.loads(process.stdout)
            except json.JSONDecodeError as error:
                raise ValueError(f"command did not return JSON: {command}: {process.stderr}") from error
            if process.returncode not in (0, 3) or result.get("status") != ("ok" if process.returncode == 0 else "error"):
                raise ValueError(f"unexpected command status: {process.returncode}: {result}")
            if expected is not None and (process.returncode == 0) != expected:
                raise ValueError(f"unexpected command result: {command}: {result}")
            return {"exit_code": process.returncode, "response": result}

        positive_dir = base / "positive"
        command = [sys.executable, str(Path(simultaneous.__file__).resolve()), "--gumol", str(gumol), "--gmx", str(gmx), "--work-dir", str(positive_dir)]
        commands.append(command)
        positive_process = subprocess.run(command, cwd=base, env=env, capture_output=True, text=True, timeout=120, check=True)
        positive = json.loads(positive_process.stdout)
        if positive.get("status") != "passed" or not all(x["status"] == "passed" for x in positive["component_crossings"]["components"]):
            raise ValueError("wrapped multiaxis positive control failed")
        positive_file = base / "positive-control.json"
        positive_file.write_text(json.dumps(positive, indent=2, allow_nan=False) + "\n")
        work = positive_dir / "validation"
        attempt, selections, policy = work / "wrapped", work / "selections.toml", work / "policy.json"
        source_record, capture, source_trr = attempt / "record.json", attempt / "capture.json", attempt / "outputs/segment.trr"
        source_sha, selection_sha, policy_sha = util.sha(source_record), util.sha(selections), util.sha(policy)
        protected = {str(path.relative_to(base)): util.sha(path) for path in (source_record, capture, source_trr, selections, policy)}

        def analyze(output):
            return [str(gumol), "offline-analysis", "--attempt", str(attempt), "--selections", str(selections), "--assembly-policy", str(policy),
                    "--output", str(output), "--record-sha256", source_sha, "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha]

        def verify(output, record_pin=None):
            command = [str(gumol), "verify-offline-analysis", "--analysis", str(output), "--record-sha256", source_sha,
                       "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha]
            if record_pin:
                command += ["--analysis-record-sha256", record_pin]
            return command

        def verified(output, record_pin):
            response = run(verify(output, record_pin), expected=True)["response"]
            if not all(response["detail"].get(key) is True for key in ("source_record_digest_matched", "selections_digest_matched", "assembly_policy_digest_matched", "analysis_record_digest_matched")):
                raise ValueError("verification did not match all four pins")

        baseline = base / "baseline"
        run(analyze(baseline), expected=True)
        baseline_pin = util.sha(baseline / "record.json")
        verified(baseline, baseline_pin)
        baseline_tree = util.snapshot_tree(baseline)
        baseline_report_sha = util.sha(baseline / "analysis.txt")
        outcomes = []
        for stage, kinds in CASES.items():
            verified(baseline, baseline_pin)
            for kind in kinds:
                output = base / f"case-{stage}-{kind}"
                if stage.startswith("verify-"):
                    run(analyze(output), expected=True)
                    record_pin = util.sha(output / "record.json")
                    verified(output, record_pin)
                    command = verify(output, record_pin)
                else:
                    record_pin = None
                    command = analyze(output)
                paths = {"source-record": source_record, "capture": capture, "source-trr": source_trr,
                         "selection": output / "selections.toml", "policy": output / "assembly-policy.json",
                         "trajectory": output / "trajectory.trr", "record": output / "record.json",
                         "report": output / ("analysis.txt" if stage.startswith("verify-") else "analysis.txt.tmp")}
                target = paths[kind]
                commands.append(command)
                outcome, before, changed = paused_mutation(command, stage, output, target, kind, probe, env)
                try:
                    if stage in ("analysis-report-write", "analysis-before-link", "verify-before-report-open") and outcome["exit_code"] != 3:
                        raise ValueError(f"mutation at a rechecked boundary was not detected: {stage} {kind}")
                    record = output / "record.json"
                    outcome["authoritative_record_state"] = json.loads(record.read_text()).get("state") if record.exists() else "missing"
                    # The report temp may have been unlinked during publication; all other
                    # changes must remain in place until the uninstrumented verification.
                    if not (stage == "analysis-before-link" and kind == "report") and target.read_bytes() != changed:
                        raise ValueError(f"mutation did not remain in place: {stage} {kind}")
                    if stage != "analysis-report-write" and (stage.startswith("verify-") or outcome["exit_code"] == 0):
                        observed = run(verify(output, record_pin), expected=False)
                        outcome["subsequent_verification"] = observed
                    elif stage == "analysis-report-write":
                        outcome["subsequent_verification"] = run(verify(output), expected=False)
                    else:
                        outcome["subsequent_verification"] = run(verify(output), expected=False)
                finally:
                    # Source files are shared between cases; restore local snapshots too,
                    # but do not rewrite an already-unlinked temporary report.
                    if target.exists():
                        target.write_bytes(before)
                if stage.startswith("verify-"):
                    verified(output, record_pin)
                verified(baseline, baseline_pin)
                outcomes.append(outcome)
        if util.sha(probe) != probe_sha or util.snapshot_tree(baseline) != baseline_tree or any(util.sha(base / k) != v for k, v in protected.items()):
            raise ValueError("source, baseline or probe changed after restoration")
        return {"positive_control_status": positive["status"], "positive_control_sha256": util.sha(positive_file),
                "component_crossings": positive["component_crossings"], "source_artifact_sha256": protected,
                "baseline_record_sha256": baseline_pin, "baseline_report_sha256": baseline_report_sha,
                "interposer_sha256": probe_sha, "interposer_compile_command": compile_command,
                "gcc_version": subprocess.check_output(["gcc", "--version"], text=True).splitlines()[0],
                "gromacs_actual_binary_sha256": positive["gromacs_actual_binary_sha256"], "gromacs_library_sha256": positive["gromacs_library_sha256"],
                "gromacs_version": positive["gromacs_version"], "cases": outcomes, "commands": commands}

    if args.work_dir:
        retained = str(args.work_dir.resolve())
        result = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-concurrent-modification-") as temporary:
            result = evaluate(Path(temporary) / "fixture")
    if util.sha(gumol) != binary_sha or util.sha(gmx) != gmx_sha or any(util.sha(ROOT / name) != value for name, value in source_hashes.items()):
        raise ValueError("source or executable changed during mutation checks")
    print(json.dumps({"schema_version": 1, "status": "passed", "purpose": "rechecks and remaining concurrent modification windows during offline analysis and verification",
                      "input_sha256": source_hashes, "gumol_executable_sha256": binary_sha, "gromacs_launcher_sha256": gmx_sha,
                      "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                      "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
                      "python_version": sys.version.split()[0], "numpy_version": np.__version__, "execution_environment": reference.THREADS,
                      "temporary_artifact_directory": retained, "result": result,
                      "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_recheck_isolation.py", "--gumol", "target/release/gumol", "--gmx", "PATH_TO_PINNED_GMX_D"],
                      "limitations": "Deterministic in-place byte mutations at five Linux syscall boundaries on one filesystem; not atomic replacement, adversarial restore, complete concurrency coverage, authentication, or study validation."}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
