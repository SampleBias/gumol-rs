#!/usr/bin/env python3
"""Compare an opt-in recorded wrapped TRR and its offline analysis."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

import reproduce_gromacs_rmsf_moments as pinned
import validate_multiselection_offline_trr as reference

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROTOCOL = HERE / "gates/20261107/assembly-offline-v3/WRAPPED_IMAGE_JUMP_PROTOCOL.md"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_image_jump(unwrapped, wrapped, steps):
    if unwrapped.shape != (20, 6, 3) or wrapped.shape != unwrapped.shape or not np.isfinite(unwrapped).all() or not np.isfinite(wrapped).all() or not np.array_equal(steps, np.arange(1, 21)):
        raise ValueError("invalid trajectory frames")
    expected = (unwrapped + 15.0) % 30.0 - 15.0
    error = float(np.max(np.abs(expected - wrapped)))
    if error > 5e-6:
        raise ValueError("wrapped frames differ from independently wrapped default coordinates")
    differences = np.diff(wrapped[:, 4, 0])
    indices = np.flatnonzero(np.abs(differences) > 29.0)
    if len(indices) != 1:
        raise ValueError("missing or multiple representative atom image jumps")
    index = int(indices[0])
    movement = float(unwrapped[index + 1, 4, 0] - unwrapped[index, 4, 0])
    if abs(movement) >= 0.1:
        raise ValueError("default trajectory is not continuous across the image jump")
    return {"atom_index": 4, "before_step": int(steps[index]), "after_step": int(steps[index + 1]),
            "wrapped_before_angstrom": float(wrapped[index, 4, 0]), "wrapped_after_angstrom": float(wrapped[index + 1, 4, 0]),
            "wrapped_jump_angstrom": float(differences[index]), "unwrapped_displacement_angstrom": movement,
            "maximum_wrapped_coordinate_error_angstrom": error}


def evaluate(gumol, gmx, base, env):
    base.mkdir(parents=True, exist_ok=False)
    reference.make_inputs(base, 300)
    coords = base / "fixture.inpcrd"
    text = coords.read_text()
    old = "14.8 -1.1 0.6  -14.7 -1.2 1.2"
    if text.count(old) != 1:
        raise ValueError("original fixture differs")
    coords.write_text(text.replace(old, "15.0005 -1.1 0.6  -14.9995 -1.2 1.2"))
    names = ("fixture.prmtop", "fixture.inpcrd", "run.toml", "selections.toml", "policy.json")
    input_hashes = {name: sha(base / name) for name in names}
    commands, logs = [], {}

    def run(arguments, *, stdin="", json_output=True):
        commands.append([str(arg) for arg in arguments])
        result = subprocess.run(arguments, input=stdin, cwd=base, env=env, capture_output=True, text=True, errors="replace")
        path = base / f"command-{len(commands):02d}.log"
        path.write_text(result.stdout + "\n" + result.stderr)
        logs[path.name] = sha(path)
        if result.returncode:
            raise RuntimeError(f"command failed: {arguments}\n{result.stdout}\n{result.stderr}")
        return json.loads(result.stdout) if json_output else result.stdout

    attempts = {"default": base / "default", "wrapped": base / "wrapped"}
    records, payloads, captures, decoded, trr_headers = {}, {}, {}, {}, {}
    for name, attempt in attempts.items():
        command = [str(gumol), "isolated-run", "--capture-final", "--run-id", "image-jump", "--attempt-id", "1", "--attempt", str(attempt)]
        if name == "wrapped":
            command.append("--wrap-trajectory")
        run([*command, str(base / "run.toml")])
        record = json.loads((attempt / "record.json").read_text())
        digest = sha(attempt / "record.json")
        verified = run([str(gumol), "verify-diagnostic", "--attempt", str(attempt), "--capture", str(attempt / "capture.json"), "--record-sha256", digest])
        if not verified["detail"].get("record_digest_matched") or not verified["detail"].get("capture_bound_to_record"):
            raise ValueError("capture verification did not match record pin")
        envelope = json.loads((attempt / "capture.json").read_text())
        payload = json.loads(envelope["payload"])
        segment = record["outputs"][0]["segment"]
        trajectory = attempt / "outputs/segment.trr"
        if segment["sha256"] != sha(trajectory) or payload["segment"] != segment or record["capture"]["sha256"] != sha(attempt / "capture.json"):
            raise ValueError("record and capture do not identify the trajectory")
        if name == "wrapped":
            if record["schema_version"] != 2 or record["trajectory_representation"] != "centered-orthorhombic-atom-v1" or payload["version"] != 4 or payload["source"]["trajectory_representation"] != record["trajectory_representation"] or segment["version"] != 2 or segment["coordinate_representation"] != record["trajectory_representation"] or "final_frame_matches_capture" in segment or segment["final_frame_matches_wrapped_capture"] is not True:
                raise ValueError("wrapped representation provenance differs")
        elif record["schema_version"] != 1 or "trajectory_representation" in record or payload["version"] != 3 or segment["version"] != 1 or segment["final_frame_matches_capture"] is not True:
            raise ValueError("default representation provenance changed")
        trr_headers[name] = reference.precision.trr_precision(trajectory, 6)
        output = base / f"{name}.g96"
        run([str(gmx), "trjconv", "-f", str(trajectory), "-o", str(output), "-pbc", "none", "-novel"], stdin="0\n", json_output=False)
        steps, times, frames = reference.read_g96(output)
        records[name], payloads[name] = record, payload
        captures[name] = {"record_sha256": digest, "capture_sha256": sha(attempt / "capture.json"), "trajectory_sha256": sha(trajectory), "decoded_g96_sha256": sha(output), "record_schema_version": record["schema_version"], "capture_version": payload["version"], "segment_version": segment["version"], "record_pin_matched": True}
        decoded[name] = (steps, times, frames)
    if any(header["real_bytes"] != 4 for header in trr_headers.values()):
        raise ValueError("the diagnostic expects recorded single-precision TRR coordinates")
    if json.loads(payloads["default"]["bundle"]) != json.loads(payloads["wrapped"]["bundle"]):
        raise ValueError("wrapping changed the captured simulation state")
    steps, times, frames = decoded["wrapped"]
    if not np.array_equal(steps, decoded["default"][0]) or not np.array_equal(times, decoded["default"][1]):
        raise ValueError("wrapped and default frame schedules differ")
    jump = check_image_jump(decoded["default"][2], frames, steps)

    attempt, analysis = attempts["wrapped"], base / "analysis"
    selection_sha, policy_sha = input_hashes["selections.toml"], input_hashes["policy.json"]
    source_sha = captures["wrapped"]["record_sha256"]
    run([str(gumol), "offline-analysis", "--attempt", str(attempt), "--selections", str(base / "selections.toml"), "--assembly-policy", str(base / "policy.json"), "--output", str(analysis), "--record-sha256", source_sha, "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha])
    analysis_sha = sha(analysis / "record.json")
    verification = run([str(gumol), "verify-offline-analysis", "--analysis", str(analysis), "--record-sha256", source_sha, "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha, "--analysis-record-sha256", analysis_sha])
    keys = ("source_record_digest_matched", "selections_digest_matched", "assembly_policy_digest_matched", "analysis_record_digest_matched")
    if not all(verification["detail"].get(key) is True for key in keys):
        raise ValueError("offline verification did not match all pins")
    record = json.loads((analysis / "record.json").read_text())
    topology, trajectory, report = attempt / "inputs/amber_prmtop.prmtop", analysis / "trajectory.trr", analysis / "analysis.txt"
    if record["schema_version"] != 3 or record["state"] != "completed" or record["coordinate_policy"] != "anchored-assembly-orthorhombic-v1" or record["frames_analyzed"] != 20 or record["resolved_selections"] != reference.SELECTIONS:
        raise ValueError("unexpected offline analysis record")
    if sha(topology) != input_hashes["fixture.prmtop"] or record["source"]["topology_sha256"] != sha(topology) or sha(trajectory) != captures["wrapped"]["trajectory_sha256"] or record["trajectory_snapshot"]["sha256"] != sha(trajectory) or record["source"]["segment"] != records["wrapped"]["outputs"][0]["segment"] or record["source"]["record_sha256"] != source_sha or record["report"]["sha256"] != sha(report):
        raise ValueError("offline source or output identity differs")
    if sha(analysis / "assembly-policy.json") != policy_sha or sha(analysis / "selections.toml") != selection_sha or json.loads((analysis / "assembly-policy.json").read_text()) != reference.policy_value():
        raise ValueError("offline policy or selection snapshot differs")
    masses, _ = reference.read_topology(topology)
    whole = np.asarray([reference.reconstruct(frame, np.asarray([30.0] * 3)) for frame in frames])
    rows, rmsf = reference.read_report(report)
    if np.max(np.abs(rows[:, 1] - times)) > reference.TIME_LIMIT:
        raise ValueError("analysis frame times differ")
    selections = {}
    for number, (name, indices) in enumerate(reference.SELECTIONS.items()):
        expected = reference.calculate(whole, masses, indices)
        if expected["rmsd"].max() <= 1e-5 or expected["rmsf"].max() <= 1e-5:
            raise ValueError("selection lacks declared non-rigid motion")
        actual = {"rg": rows[:, 2 + number * 2], "rmsd": rows[:, 3 + number * 2], "rmsf": rmsf[name]}
        difference = {kind: np.abs(actual[kind] - expected[kind]) for kind in actual}
        if any(not np.isfinite(values).all() or values.max() > reference.LIMIT for values in difference.values()):
            raise ValueError(f"{name} exceeds observable tolerance")
        selections[name] = {"indices": indices, "reference_fit_singular_values_angstrom": expected["singular"].tolist(),
                            "maximum_reference_rmsd_angstrom": float(expected["rmsd"].max()), "maximum_reference_rmsf_angstrom": float(expected["rmsf"].max()),
                            "maximum_absolute_difference_angstrom": {kind: float(values.max()) for kind, values in difference.items()},
                            "absolute_differences_angstrom": {kind: values.tolist() for kind, values in difference.items()},
                            "observed_angstrom": {kind: values.tolist() for kind, values in actual.items()},
                            "reference_angstrom": {kind: expected[kind].tolist() for kind in actual}}
    checked_files = {str(path.relative_to(base)): sha(path) for path in (analysis / "record.json", trajectory, report, topology, analysis / "assembly-policy.json", analysis / "selections.toml", attempts["default"] / "record.json", attempts["wrapped"] / "record.json", attempts["default"] / "capture.json", attempts["wrapped"] / "capture.json", attempts["default"] / "outputs/segment.trr", attempts["wrapped"] / "outputs/segment.trr")}
    if (any(sha(base / name) != digest for name, digest in input_hashes.items())
        or sha(analysis / "record.json") != analysis_sha or sha(report) != record["report"]["sha256"]
        or any(sha(attempts[name] / "record.json") != captures[name]["record_sha256"]
               or sha(attempts[name] / "capture.json") != captures[name]["capture_sha256"]
               or sha(attempts[name] / "outputs/segment.trr") != captures[name]["trajectory_sha256"]
               for name in attempts)):
        raise ValueError("checked input or output changed during comparison")
    return {"input_sha256": input_hashes, "checked_file_sha256": checked_files, "commands": commands, "command_log_sha256": logs,
            "captures": captures, "captured_bundles_identical": True, "trr_headers": trr_headers, "image_jump": jump,
            "offline_analysis_record_sha256": analysis_sha, "offline_report_sha256": sha(report), "offline_verification_all_pins_matched": True,
            "steps": steps.tolist(), "times_ps": times.tolist(), "selections": selections}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    env = {**os.environ, **reference.THREADS}
    for key in ("LD_PRELOAD", "LD_LIBRARY_PATH", "LD_AUDIT", "LD_DEBUG"):
        env.pop(key, None)
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_hash, launcher_hash = sha(gumol), sha(gmx)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(reference.earlier.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = actual.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if sha(actual) != expected or actual.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or sha(library) != pinned.LIBRARY_SHA256:
        raise ValueError("GROMACS differs from pinned build")
    dependencies = subprocess.check_output(["ldd", str(actual)], env=env, text=True)
    lines = [line.strip() for line in dependencies.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(lines) != 1 or Path(lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("unexpected GROMACS library resolution")
    sources = [PROTOCOL, Path(__file__).resolve(), Path(reference.__file__).resolve(), Path(reference.precision.__file__).resolve(), Path(reference.pinned.__file__).resolve(), Path(reference.earlier.__file__).resolve(), reference.earlier.ENVIRONMENT,
               ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "src/run_record.rs", ROOT / "src/run_record/diagnostic.rs", ROOT / "src/run_record/diagnostic/offline.rs", ROOT / "src/run_record/diagnostic/offline_assembly.rs",
               ROOT / "gumol-input/src/verified_amber.rs", ROOT / "gumol-core/src/sys/config/cells.rs", ROOT / "gumol-core/src/sys/chfl.rs", ROOT / "gumol-sim/src/analysis/mod.rs", ROOT / "gumol-sim/src/analysis/assembly.rs", ROOT / "gumol-sim/src/analysis/reconstruct.rs", ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "gumol-sim/src/analysis/geometry.rs", ROOT / "gumol-sim/src/output/analysis.rs"]
    hashes = {str(path.relative_to(ROOT)): sha(path) for path in sources}
    if args.work_dir:
        retained = str(args.work_dir.resolve())
        outcome = evaluate(gumol, gmx, Path(retained), env)
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-wrapped-jump-") as temporary:
            outcome = evaluate(gumol, gmx, Path(temporary) / "fixture", env)
    if sha(gumol) != gumol_hash or sha(gmx) != launcher_hash or sha(actual) != expected or sha(library) != pinned.LIBRARY_SHA256 or any(sha(ROOT / name) != value for name, value in hashes.items()):
        raise ValueError("source or executable changed during evaluation")
    result = {"schema_version": 1, "status": "passed", "purpose": "verified recorded wrapped TRR image jump and multiselection offline analysis",
              "input_sha256": hashes, "gumol_executable_sha256": gumol_hash, "gromacs_launcher_sha256": launcher_hash,
              "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": pinned.LIBRARY_SHA256, "gromacs_version": version,
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "python_version": sys.version.split()[0], "numpy_version": np.__version__, "execution_environment": reference.THREADS,
              "limits": {"observable_absolute_angstrom": reference.LIMIT, "time_absolute_ps": reference.TIME_LIMIT, "wrapped_coordinate_absolute_angstrom": 5e-6},
              "temporary_artifact_directory": retained, "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_wrapped_image_jump.py", "--gumol", "target/release/gumol", "--gmx", "PATH_TO_PINNED_GMX_D"],
              "result": outcome, "limitations": "Targeted synthetic fixture selected after the earlier crossing observation. GROMACS is a decoder, not an independent simulation. Local pins are not independent authentication; no continuous no-jump or study validation."}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
