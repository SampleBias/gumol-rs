#!/usr/bin/env python3
"""Validate simultaneous recorded image jumps through offline analysis."""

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
import validate_wrapped_image_jump as previous

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIXTURE = HERE / "fixtures/multiaxis_wrapped_probe.json"
PROTOCOL = HERE / "gates/20261107/assembly-offline-v3/MULTIAXIS_WRAPPED_PROTOCOL.md"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_coordinates(directory, positions):
    points = np.asarray(positions, dtype=float)
    if points.shape != (6, 3) or not np.isfinite(points).all():
        raise ValueError("invalid fixture coordinates")
    lines = ["multiaxis assembly", "       6"]
    for start in (0, 3):
        lines.append(" ".join(f"{value:.10f}" for value in points[start:start + 3].flatten()))
    lines.extend([" 0 0 0  0 0 0  0 0 0", " 0 0 0  0 0 0  0 0 0", " 30 30 30 90 90 90"])
    (directory / "fixture.inpcrd").write_text("\n".join(lines) + "\n")


def calibrate(positions, frames, steps, fixture):
    positions = np.asarray(positions, dtype=float)
    if positions.shape != (6, 3) or frames.shape != (20, 6, 3) or not np.isfinite(positions).all() or not np.isfinite(frames).all() or not np.array_equal(steps, np.arange(1, 21)):
        raise ValueError("invalid calibration frames")
    before, after = fixture["target_before_step"], fixture["target_after_step"]
    if (before, after) != (10, 11):
        raise ValueError("unexpected target interval")
    adjusted = positions.copy()
    observations = []
    for target in fixture["targets"]:
        component, atom, axis = target["component"], target["representative"], target["axis"]
        first, second = float(frames[before - 1, atom, axis]), float(frames[after - 1, atom, axis])
        if not first > second or first - second < 1e-5:
            raise ValueError("calibration motion is not sufficiently resolved in the declared direction")
        shift = 15.0 - 0.5 * (first + second)
        if not np.isfinite(shift) or shift == 0 or abs(shift) > fixture["max_calibration_shift_angstrom"]:
            raise ValueError("calibration shift is outside the declared bounds")
        adjusted[component * 2:component * 2 + 2, axis] += shift
        observations.append({**target, "calibration_before_angstrom": first, "calibration_after_angstrom": second,
                             "component_shift_angstrom": shift})
    return adjusted, observations


def compare_jumps(unwrapped, wrapped, steps, fixture):
    if unwrapped.shape != (20, 6, 3) or wrapped.shape != unwrapped.shape or not np.isfinite(unwrapped).all() or not np.isfinite(wrapped).all() or not np.array_equal(steps, np.arange(1, 21)):
        raise ValueError("invalid validation frames")
    expected = (unwrapped + 15.0) % 30.0 - 15.0
    coordinate_error = float(np.max(np.abs(expected - wrapped)))
    if coordinate_error > 5e-6:
        raise ValueError("recorded images differ from centered images of the default trajectory")
    differences = np.diff(wrapped, axis=0)
    events = []
    for frame, atom, axis in np.argwhere(np.abs(differences) > 29.0):
        frame, atom, axis = int(frame), int(atom), int(axis)
        movement = float(unwrapped[frame + 1, atom, axis] - unwrapped[frame, atom, axis])
        if abs(movement) >= 0.1:
            raise ValueError("an apparent image jump has a large unwrapped displacement")
        events.append({"before_step": int(steps[frame]), "after_step": int(steps[frame + 1]),
                       "atom": atom, "axis": axis, "wrapped_before_angstrom": float(wrapped[frame, atom, axis]),
                       "wrapped_after_angstrom": float(wrapped[frame + 1, atom, axis]),
                       "jump_angstrom": float(differences[frame, atom, axis]),
                       "unwrapped_displacement_angstrom": movement})
    targets = []
    for target in fixture["targets"]:
        matching = [event for event in events if event["atom"] == target["representative"] and event["axis"] == target["axis"]]
        passed = len(matching) == 1 and matching[0]["before_step"] == fixture["target_before_step"] and matching[0]["after_step"] == fixture["target_after_step"]
        targets.append({**target, "status": "passed" if passed else "partial", "events": matching})
    lengths = np.asarray([30.0] * 3)
    default_whole = np.asarray([reference.reconstruct(frame, lengths) for frame in unwrapped])
    wrapped_whole = np.asarray([reference.reconstruct(frame, lengths) for frame in wrapped])
    default_relative = default_whole - default_whole[:, :1, :]
    wrapped_relative = wrapped_whole - wrapped_whole[:, :1, :]
    relative_error = float(np.max(np.abs(default_relative - wrapped_relative)))
    if relative_error > 2e-5:
        raise ValueError("reconstructed root-relative coordinates differ")
    root_jump = float(wrapped_whole[10, 0, 0] - wrapped_whole[9, 0, 0])
    return {"status": "passed" if all(item["status"] == "passed" for item in targets) else "partial",
            "target_events": targets, "all_detected_image_jumps": events,
            "maximum_wrapped_coordinate_error_angstrom": coordinate_error,
            "maximum_reconstructed_root_relative_error_angstrom": relative_error,
            "reconstructed_root_x_jump_angstrom": root_jump}


def calibration_run(gumol, gmx, base, fixture, env):
    base.mkdir(parents=True, exist_ok=False)
    reference.make_inputs(base, 300)
    write_coordinates(base, fixture["coordinates"])
    input_names = ("fixture.prmtop", "fixture.inpcrd", "run.toml", "selections.toml", "policy.json")
    inputs = {name: sha(base / name) for name in input_names}
    commands, logs = [], {}

    def run(arguments, *, stdin="", json_output=True):
        commands.append([str(item) for item in arguments])
        proc = subprocess.run(arguments, input=stdin, cwd=base, env=env, capture_output=True, text=True, errors="replace")
        log = base / f"command-{len(commands):02d}.log"
        log.write_text(proc.stdout + "\n" + proc.stderr)
        logs[log.name] = sha(log)
        if proc.returncode:
            raise RuntimeError(f"calibration command failed: {arguments}\n{proc.stdout}\n{proc.stderr}")
        return json.loads(proc.stdout) if json_output else proc.stdout

    attempt = base / "attempt"
    run([str(gumol), "isolated-run", "--capture-final", "--run-id", "multiaxis-calibration", "--attempt-id", "1", "--attempt", str(attempt), str(base / "run.toml")])
    record_sha = sha(attempt / "record.json")
    verified = run([str(gumol), "verify-diagnostic", "--attempt", str(attempt), "--capture", str(attempt / "capture.json"), "--record-sha256", record_sha])
    if verified["detail"].get("record_digest_matched") is not True or verified["detail"].get("capture_bound_to_record") is not True:
        raise ValueError("calibration record pin did not match")
    record = json.loads((attempt / "record.json").read_text())
    trajectory, topology, capture = attempt / "outputs/segment.trr", attempt / "inputs/amber_prmtop.prmtop", attempt / "capture.json"
    if record["schema_version"] != 1 or record["capture"]["version"] != 3 or record["outputs"][0]["segment"]["version"] != 1 or record["outputs"][0]["segment"]["sha256"] != sha(trajectory) or record["capture"]["sha256"] != sha(capture) or sha(topology) != inputs["fixture.prmtop"]:
        raise ValueError("calibration record identity differs")
    header = reference.precision.trr_precision(trajectory, 6)
    if header["real_bytes"] != 4:
        raise ValueError("calibration trajectory is not single precision")
    decoded = base / "decoded.g96"
    run([str(gmx), "trjconv", "-f", str(trajectory), "-o", str(decoded), "-pbc", "none", "-novel"], stdin="0\n", json_output=False)
    steps, times, frames = reference.read_g96(decoded)
    adjusted, shifts = calibrate(fixture["coordinates"], frames, steps, fixture)
    if sha(attempt / "record.json") != record_sha or record["capture"]["sha256"] != sha(capture) or record["outputs"][0]["segment"]["sha256"] != sha(trajectory) or any(sha(base / name) != value for name, value in inputs.items()):
        raise ValueError("calibration input or output changed")
    return adjusted, {"input_sha256": inputs, "source_record_sha256": record_sha, "capture_sha256": sha(capture),
                      "trajectory_sha256": sha(trajectory), "decoded_g96_sha256": sha(decoded), "trr_header": header,
                      "record_pin_matched": True, "commands": commands, "command_log_sha256": logs,
                      "calibration_steps": steps.tolist(), "calibration_times_ps": times.tolist(), "shifts": shifts}


def validation_run(gumol, gmx, base, positions, fixture, env):
    base.mkdir(parents=True, exist_ok=False)
    reference.make_inputs(base, 300)
    write_coordinates(base, positions)
    names = ("fixture.prmtop", "fixture.inpcrd", "run.toml", "selections.toml", "policy.json")
    inputs = {name: sha(base / name) for name in names}
    commands, logs = [], {}

    def run(arguments, *, stdin="", json_output=True):
        commands.append([str(item) for item in arguments])
        proc = subprocess.run(arguments, input=stdin, cwd=base, env=env, capture_output=True, text=True, errors="replace")
        log = base / f"command-{len(commands):02d}.log"
        log.write_text(proc.stdout + "\n" + proc.stderr)
        logs[log.name] = sha(log)
        if proc.returncode:
            raise RuntimeError(f"validation command failed: {arguments}\n{proc.stdout}\n{proc.stderr}")
        return json.loads(proc.stdout) if json_output else proc.stdout

    attempts = {"default": base / "default", "wrapped": base / "wrapped"}
    records, payloads, identities, decoded = {}, {}, {}, {}
    for name, attempt in attempts.items():
        command = [str(gumol), "isolated-run", "--capture-final", "--run-id", "multiaxis-validation", "--attempt-id", "1", "--attempt", str(attempt)]
        if name == "wrapped":
            command.append("--wrap-trajectory")
        run([*command, str(base / "run.toml")])
        record_path, capture, trajectory = attempt / "record.json", attempt / "capture.json", attempt / "outputs/segment.trr"
        record = json.loads(record_path.read_text())
        record_sha = sha(record_path)
        verified = run([str(gumol), "verify-diagnostic", "--attempt", str(attempt), "--capture", str(capture), "--record-sha256", record_sha])
        if verified["detail"].get("record_digest_matched") is not True or verified["detail"].get("capture_bound_to_record") is not True:
            raise ValueError("validation capture pin did not match")
        envelope = json.loads(capture.read_text())
        payload = json.loads(envelope["payload"])
        segment = record["outputs"][0]["segment"]
        if segment["sha256"] != sha(trajectory) or payload["segment"] != segment or record["capture"]["sha256"] != sha(capture):
            raise ValueError("validation record and trajectory identities differ")
        if name == "wrapped":
            if record["schema_version"] != 2 or record["trajectory_representation"] != "centered-orthorhombic-atom-v1" or payload["version"] != 4 or payload["source"]["trajectory_representation"] != record["trajectory_representation"] or segment["version"] != 2 or segment["coordinate_representation"] != record["trajectory_representation"] or "final_frame_matches_capture" in segment or segment["final_frame_matches_wrapped_capture"] is not True:
                raise ValueError("wrapped trajectory provenance differs")
        elif record["schema_version"] != 1 or "trajectory_representation" in record or payload["version"] != 3 or segment["version"] != 1 or segment["final_frame_matches_capture"] is not True:
            raise ValueError("default trajectory provenance differs")
        header = reference.precision.trr_precision(trajectory, 6)
        if header["real_bytes"] != 4:
            raise ValueError("validation TRR is not single precision")
        output = base / f"{name}.g96"
        run([str(gmx), "trjconv", "-f", str(trajectory), "-o", str(output), "-pbc", "none", "-novel"], stdin="0\n", json_output=False)
        steps, times, frames = reference.read_g96(output)
        records[name], payloads[name], decoded[name] = record, payload, (steps, times, frames)
        identities[name] = {"record_sha256": record_sha, "capture_sha256": sha(capture), "trajectory_sha256": sha(trajectory),
                            "decoded_g96_sha256": sha(output), "trr_header": header, "record_pin_matched": True,
                            "record_schema_version": record["schema_version"], "capture_version": payload["version"], "segment_version": segment["version"]}
    if json.loads(payloads["default"]["bundle"]) != json.loads(payloads["wrapped"]["bundle"]):
        raise ValueError("wrapping changed the captured simulation state")
    steps, times, frames = decoded["wrapped"]
    if not np.array_equal(steps, decoded["default"][0]) or not np.array_equal(times, decoded["default"][1]):
        raise ValueError("trajectory schedules differ")
    image_jump = compare_jumps(decoded["default"][2], frames, steps, fixture)
    attempt, analysis = attempts["wrapped"], base / "analysis"
    source_sha, selection_sha, policy_sha = identities["wrapped"]["record_sha256"], inputs["selections.toml"], inputs["policy.json"]
    run([str(gumol), "offline-analysis", "--attempt", str(attempt), "--selections", str(base / "selections.toml"), "--assembly-policy", str(base / "policy.json"), "--output", str(analysis), "--record-sha256", source_sha, "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha])
    analysis_sha = sha(analysis / "record.json")
    verified = run([str(gumol), "verify-offline-analysis", "--analysis", str(analysis), "--record-sha256", source_sha, "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha, "--analysis-record-sha256", analysis_sha])
    if not all(verified["detail"].get(key) is True for key in ("source_record_digest_matched", "selections_digest_matched", "assembly_policy_digest_matched", "analysis_record_digest_matched")):
        raise ValueError("offline analysis pins did not match")
    record = json.loads((analysis / "record.json").read_text())
    topology, trajectory, report = attempt / "inputs/amber_prmtop.prmtop", analysis / "trajectory.trr", analysis / "analysis.txt"
    if record["schema_version"] != 3 or record["state"] != "completed" or record["coordinate_policy"] != "anchored-assembly-orthorhombic-v1" or record["reference"] != "first-trajectory-frame" or record["frames_analyzed"] != 20 or record["resolved_selections"] != reference.SELECTIONS:
        raise ValueError("offline record differs")
    if sha(topology) != inputs["fixture.prmtop"] or record["source"]["topology_sha256"] != sha(topology) or sha(trajectory) != identities["wrapped"]["trajectory_sha256"] or record["trajectory_snapshot"]["sha256"] != sha(trajectory) or record["source"]["segment"] != records["wrapped"]["outputs"][0]["segment"] or record["source"]["record_sha256"] != source_sha or record["source"]["capture_sha256"] != identities["wrapped"]["capture_sha256"] or record["report"]["sha256"] != sha(report):
        raise ValueError("offline source or report identity differs")
    if sha(analysis / "assembly-policy.json") != policy_sha or sha(analysis / "selections.toml") != selection_sha or record["assembly_policy"]["sha256"] != policy_sha or record["selections"]["sha256"] != selection_sha or json.loads((analysis / "assembly-policy.json").read_text()) != reference.policy_value():
        raise ValueError("offline policy or selections differ")
    expected_reconstruction = {"version": 1, "method": "bonded-components-explicit-link-graph-per-frame", "cell": "fixed-orthorhombic", "max_bond_angstrom_bits": "4000000000000000", "root_atom": 0, "root_molecule_id": 0,
                               "members": [{"representative_atom": index, "molecule_id": index // 2, "atom_indices": [index, index + 1], "bond_pairs": [[index, index + 1]]} for index in (0, 2, 4)], "links": reference.policy_value()["links"]}
    if record["reconstruction"] != expected_reconstruction:
        raise ValueError("recorded reconstruction differs from the declared topology and policy")
    masses, _ = reference.read_topology(topology)
    whole = np.asarray([reference.reconstruct(frame, np.asarray([30.0] * 3)) for frame in frames])
    rows, rmsf = reference.read_report(report)
    if np.max(np.abs(rows[:, 1] - times)) > reference.TIME_LIMIT:
        raise ValueError("offline times differ from decoded trajectory")
    selections = {}
    for number, (name, indices) in enumerate(reference.SELECTIONS.items()):
        expected = reference.calculate(whole, masses, indices)
        if expected["rmsd"].max() <= 1e-5 or expected["rmsf"].max() <= 1e-5:
            raise ValueError("selection has insufficient non-rigid motion")
        actual = {"rg": rows[:, 2 + number * 2], "rmsd": rows[:, 3 + number * 2], "rmsf": rmsf[name]}
        differences = {kind: np.abs(actual[kind] - expected[kind]) for kind in actual}
        if any(not np.isfinite(values).all() or values.max() > reference.LIMIT for values in differences.values()):
            raise ValueError(f"{name} exceeds the declared observable tolerance")
        selections[name] = {"indices": indices, "reference_fit_singular_values_angstrom": expected["singular"].tolist(),
                            "maximum_reference_rmsd_angstrom": float(expected["rmsd"].max()), "maximum_reference_rmsf_angstrom": float(expected["rmsf"].max()),
                            "maximum_absolute_difference_angstrom": {kind: float(values.max()) for kind, values in differences.items()},
                            "absolute_differences_angstrom": {kind: values.tolist() for kind, values in differences.items()},
                            "observed_angstrom": {kind: values.tolist() for kind, values in actual.items()},
                            "reference_angstrom": {kind: expected[kind].tolist() for kind in actual}}
    checked_paths = (analysis / "record.json", trajectory, report, topology, analysis / "assembly-policy.json", analysis / "selections.toml",
                     *(attempt / name for attempt in attempts.values() for name in ("record.json", "capture.json", "outputs/segment.trr")))
    checked = {str(path.relative_to(base)): sha(path) for path in checked_paths}
    if (any(sha(base / name) != digest for name, digest in inputs.items()) or sha(analysis / "record.json") != analysis_sha
        or sha(report) != record["report"]["sha256"] or sha(trajectory) != identities["wrapped"]["trajectory_sha256"]
        or any(sha(attempts[name] / "record.json") != identities[name]["record_sha256"] or sha(attempts[name] / "capture.json") != identities[name]["capture_sha256"] or sha(attempts[name] / "outputs/segment.trr") != identities[name]["trajectory_sha256"] for name in attempts)):
        raise ValueError("validation input or output changed")
    return {"input_sha256": inputs, "checked_file_sha256": checked, "commands": commands, "command_log_sha256": logs,
            "captures": identities, "captured_bundles_identical": True, "image_jump": image_jump,
            "offline_analysis_record_sha256": analysis_sha, "offline_report_sha256": sha(report), "offline_verification_all_pins_matched": True,
            "steps": steps.tolist(), "times_ps": times.tolist(), "selections": selections}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new directory for retained artifacts")
    args = parser.parse_args()
    env = {**os.environ, **reference.THREADS}
    for key in ("LD_PRELOAD", "LD_LIBRARY_PATH", "LD_AUDIT", "LD_DEBUG"):
        env.pop(key, None)
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_hash, launcher_hash = sha(gumol), sha(gmx)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    executable = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(reference.earlier.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = executable.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if sha(executable) != expected or executable.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or sha(library) != pinned.LIBRARY_SHA256:
        raise ValueError("GROMACS differs from the pinned build")
    deps = subprocess.check_output(["ldd", str(executable)], env=env, text=True)
    lines = [line.strip() for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(lines) != 1 or Path(lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("GROMACS dynamic library resolution differs")
    fixture = json.loads(FIXTURE.read_text())
    if fixture["targets"] != [{"component": 0, "representative": 0, "axis": 0}, {"component": 1, "representative": 2, "axis": 1}, {"component": 2, "representative": 4, "axis": 2}] or fixture["max_calibration_shift_angstrom"] != 0.02:
        raise ValueError("fixture differs from declared diagnostic domain")
    sources = [PROTOCOL, FIXTURE, Path(__file__).resolve(), Path(previous.__file__).resolve(), Path(reference.__file__).resolve(),
               Path(reference.precision.__file__).resolve(), Path(reference.pinned.__file__).resolve(), Path(reference.earlier.__file__).resolve(), reference.earlier.ENVIRONMENT,
               ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "src/run_record.rs", ROOT / "src/run_record/diagnostic.rs", ROOT / "src/run_record/diagnostic/offline.rs", ROOT / "src/run_record/diagnostic/offline_assembly.rs",
               ROOT / "gumol-input/src/verified_amber.rs", ROOT / "gumol-core/src/sys/config/cells.rs", ROOT / "gumol-core/src/sys/chfl.rs", ROOT / "gumol-sim/src/analysis/mod.rs", ROOT / "gumol-sim/src/analysis/assembly.rs", ROOT / "gumol-sim/src/analysis/reconstruct.rs", ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "gumol-sim/src/analysis/geometry.rs", ROOT / "gumol-sim/src/output/analysis.rs"]
    source_hashes = {str(path.relative_to(ROOT)): sha(path) for path in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        adjusted, calibration = calibration_run(gumol, gmx, base / "calibration", fixture, env)
        validation = validation_run(gumol, gmx, base / "validation", adjusted, fixture, env)
        calibration_base = base / "calibration"
        if (sha(calibration_base / "attempt/record.json") != calibration["source_record_sha256"]
            or sha(calibration_base / "attempt/capture.json") != calibration["capture_sha256"]
            or sha(calibration_base / "attempt/outputs/segment.trr") != calibration["trajectory_sha256"]
            or sha(calibration_base / "decoded.g96") != calibration["decoded_g96_sha256"]
            or any(sha(calibration_base / name) != digest for name, digest in calibration["input_sha256"].items())):
            raise ValueError("calibration artifacts changed during validation")
        return adjusted, calibration, validation

    if args.work_dir:
        retained = str(args.work_dir.resolve())
        adjusted, calibration, validation = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-multiaxis-jumps-") as temporary:
            adjusted, calibration, validation = evaluate(Path(temporary) / "fixture")
    if sha(gumol) != gumol_hash or sha(gmx) != launcher_hash or sha(executable) != expected or sha(library) != pinned.LIBRARY_SHA256 or any(sha(ROOT / name) != digest for name, digest in source_hashes.items()):
        raise ValueError("source or executable changed during evaluation")
    result = {"schema_version": 1, "status": validation["image_jump"]["status"],
              "purpose": "calibrated simultaneous multiaxis recorded image jumps through offline analysis",
              "input_sha256": source_hashes, "gumol_executable_sha256": gumol_hash, "gromacs_launcher_sha256": launcher_hash,
              "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": pinned.LIBRARY_SHA256, "gromacs_version": version,
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "python_version": sys.version.split()[0], "numpy_version": np.__version__, "execution_environment": reference.THREADS,
              "limits": {"observable_absolute_angstrom": reference.LIMIT, "time_absolute_ps": reference.TIME_LIMIT,
                         "wrapped_coordinate_absolute_angstrom": 5e-6, "root_relative_absolute_angstrom": 2e-5},
              "temporary_artifact_directory": retained, "adjusted_input_coordinates_angstrom": adjusted.tolist(),
              "calibration": calibration, "validation": validation,
              "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_multiaxis_wrapped_jumps.py", "--gumol", "target/release/gumol", "--gmx", "PATH_TO_PINNED_GMX_D"],
              "limitations": "Targeted calibrated synthetic fixture; local pins are not authentication. GROMACS is a trajectory decoder, not an independent simulation. No continuous no-jump or study-model validation."}
    print(json.dumps(result, indent=2, allow_nan=False))
    if result["status"] != "passed":
        sys.exit(1)


if __name__ == "__main__":
    main()
