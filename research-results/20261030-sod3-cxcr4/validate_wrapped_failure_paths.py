#!/usr/bin/env python3
"""Exercise rejection paths for recorded wrapped assembly analyses."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

import numpy as np

import validate_multiaxis_wrapped_jumps as multiaxis
import validate_multiselection_offline_trr as reference
import validate_simultaneous_components as simultaneous

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROTOCOL = HERE / "gates/20261107/assembly-offline-v3/WRAPPED_FAILURE_PROTOCOL.md"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def binary64_bits(value):
    if not np.isfinite(value) or not 0 < value < 15:
        raise ValueError("invalid policy bound")
    return struct.pack(">d", value).hex()


def read_recorded_trr(path):
    """Decode the specific single-precision, six-atom TRR layout in this test."""
    data = path.read_bytes()
    offset, steps, times, frames = 0, [], [], []
    while offset < len(data):
        if len(data) - offset < 84:
            raise ValueError("truncated TRR header")
        magic, capacity, length = struct.unpack_from(">3i", data, offset)
        if (magic, capacity, length) != (1993, 13, 12) or data[offset + 12:offset + 24] != b"GMX_trn_file":
            raise ValueError("unexpected TRR identity")
        header = struct.unpack_from(">13i", data, offset + 24)
        sizes, atoms, step, nre = header[:10], header[10], header[11], header[12]
        if tuple(sizes) != (0, 0, 36, 0, 0, 0, 0, 72, 72, 0) or atoms != 6 or nre != 0:
            raise ValueError("unexpected TRR field sizes or atom count")
        end = offset + 84 + sum(sizes)
        if end > len(data):
            raise ValueError("truncated TRR frame")
        time, coupling = struct.unpack_from(">2f", data, offset + 76)
        box = np.asarray(struct.unpack_from(">9f", data, offset + 84)).reshape(3, 3)
        positions = np.asarray(struct.unpack_from(">18f", data, offset + 120)).reshape(6, 3) * 10.0
        velocities = np.asarray(struct.unpack_from(">18f", data, offset + 192)).reshape(6, 3)
        if not np.isfinite(positions).all() or not np.isfinite(velocities).all() or not np.isfinite(time) or not np.isfinite(coupling) or not np.allclose(box, np.eye(3) * 3.0, atol=1e-7, rtol=0):
            raise ValueError("invalid TRR values or cell")
        steps.append(step)
        times.append(time)
        frames.append(positions)
        offset = end
    frames, steps, times = np.asarray(frames), np.asarray(steps), np.asarray(times)
    if frames.shape != (20, 6, 3) or not np.array_equal(steps, np.arange(1, 21)) or not np.allclose(times, steps * 0.0001, atol=1e-8, rtol=0):
        raise ValueError("unexpected TRR steps or times")
    return steps, times, frames


def choose_later_bound(distances):
    """Choose the widest observed gap above all values through step 11."""
    values = np.asarray(distances, dtype=float)
    if values.shape != (20,) or not np.isfinite(values).all():
        raise ValueError("invalid distance series")
    early_max = float(values[:11].max())
    candidates = sorted(set([early_max, *[float(x) for x in values[11:] if x > early_max]]))
    if len(candidates) < 2:
        raise ValueError("no later bound violation can be isolated")
    lower, upper = max(zip(candidates[:-1], candidates[1:]), key=lambda pair: pair[1] - pair[0])
    bound = (lower + upper) / 2.0
    margin = float(np.min(np.abs(values - bound)))
    failing = np.flatnonzero(values >= bound)
    if not 0 < bound < 15 or margin < 1e-6 or not len(failing) or failing[0] < 11:
        raise ValueError("cannot isolate a well-resolved post-jump failure")
    return bound, int(failing[0] + 1), margin


def partial_steps(path):
    if not path.exists():
        return None
    rows = path.read_text().splitlines()
    headers = [i for i, line in enumerate(rows) if line.startswith("# step time_ps ")]
    if len(headers) != 1 or "# gumol analysis end" in rows:
        raise ValueError("unexpected incomplete report structure")
    values = []
    for line in rows[headers[0] + 1:]:
        if line.startswith("#"):
            break
        fields = line.split()
        if len(fields) != 8:
            raise ValueError("invalid incomplete report row")
        values.append(int(fields[0]))
    return values


def fixture_inputs(directory, kind):
    reference.make_inputs(directory, 300)
    if kind == "bond":
        coordinates = [[0, 0, 0], [15, 0, 0], [0, 1, 0], [15, 1, 0], [0, 0, 1], [15, 0, 1]]
        topology = directory / "fixture.prmtop"
        text = topology.read_text()
        old = f"%FLAG BOND_EQUIL_VALUE\n%FORMAT(5E16.8)\n{1.0:16.8E}\n"
        new = f"%FLAG BOND_EQUIL_VALUE\n%FORMAT(5E16.8)\n{15.0:16.8E}\n"
        if text.count(old) != 1:
            raise ValueError("unexpected bond equilibrium section")
        topology.write_text(text.replace(old, new))
    elif kind == "link":
        coordinates = [[0, 0, 0], [0, 1, 0], [15, 0, 0], [15, 1, 0], [1, 0, 1], [1, 1, 1]]
    else:
        raise ValueError("unknown ambiguity fixture")
    multiaxis.write_coordinates(directory, coordinates)
    run = directory / "run.toml"
    text = run.read_text()
    if text.count("300 K") != 2:
        raise ValueError("unexpected temperature configuration")
    run.write_text(text.replace("300 K", "1e-24 K"))
    policy = reference.policy_value()
    if kind == "link":
        policy["links"][0]["max_distance_angstrom_bits"] = binary64_bits(14.9)
    (directory / "policy.json").write_text(json.dumps(policy, sort_keys=True) + "\n")
    return policy


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new directory to retain temporary artifacts")
    args = parser.parse_args()
    env = {**os.environ, **reference.THREADS}
    for key in ("LD_PRELOAD", "LD_LIBRARY_PATH", "LD_AUDIT", "LD_DEBUG"):
        env.pop(key, None)
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_sha, gmx_sha = sha(gumol), sha(gmx)
    sources = [PROTOCOL, Path(__file__).resolve(), Path(simultaneous.__file__).resolve(), simultaneous.FIXTURE, simultaneous.PROTOCOL,
               Path(multiaxis.__file__).resolve(), Path(reference.__file__).resolve(), Path(reference.precision.__file__).resolve(),
               Path(reference.pinned.__file__).resolve(), Path(reference.earlier.__file__).resolve(), reference.earlier.ENVIRONMENT,
               ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "src/run_record.rs", ROOT / "src/run_record/diagnostic.rs", ROOT / "src/run_record/diagnostic/offline.rs", ROOT / "src/run_record/diagnostic/offline_assembly.rs",
               ROOT / "gumol-input/src/verified_amber.rs", ROOT / "gumol-core/src/sys/config/cells.rs", ROOT / "gumol-core/src/sys/chfl.rs", ROOT / "gumol-sim/src/analysis/mod.rs", ROOT / "gumol-sim/src/analysis/assembly.rs", ROOT / "gumol-sim/src/analysis/reconstruct.rs", ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "gumol-sim/src/analysis/geometry.rs", ROOT / "gumol-sim/src/output/analysis.rs"]
    source_hashes = {str(path.relative_to(ROOT)): sha(path) for path in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        commands, logs = [], {}

        def run(command, *, expected_success=True, message=None):
            commands.append([str(item) for item in command])
            process = subprocess.run(command, cwd=base, env=env, capture_output=True, text=True, errors="replace")
            log = base / f"command-{len(commands):02d}.log"
            log.write_text(process.stdout + "\n" + process.stderr)
            logs[log.name] = sha(log)
            try:
                result = json.loads(process.stdout)
            except json.JSONDecodeError as error:
                raise ValueError(f"command did not return one JSON result: {command}") from error
            if (process.returncode == 0) != expected_success or (message and message not in result.get("message", "")):
                raise RuntimeError(f"unexpected command outcome ({process.returncode}): {command}\n{process.stdout}\n{process.stderr}")
            if expected_success and result.get("status") not in ("ok", "passed"):
                raise ValueError("success command returned unexpected JSON status")
            if not expected_success and (process.returncode != 3 or result.get("status") != "error"):
                raise ValueError("failure did not follow the CLI JSON error contract")
            return result, process.returncode

        fixture_dir = base / "positive"
        positive, _ = run([sys.executable, str(Path(simultaneous.__file__).resolve()), "--gumol", str(gumol), "--gmx", str(gmx), "--work-dir", str(fixture_dir)])
        if positive["status"] != "passed" or not all(item["status"] == "passed" for item in positive["component_crossings"]["components"]):
            raise ValueError("the wrapped multiaxis positive control did not pass")
        positive_json = base / "positive-control.json"
        positive_json.write_text(json.dumps(positive, indent=2, allow_nan=False) + "\n")
        work = fixture_dir / "validation"
        attempt, analysis = work / "wrapped", work / "analysis"
        selection, policy_path = work / "selections.toml", work / "policy.json"
        source_record, source_capture = attempt / "record.json", attempt / "capture.json"
        source_trajectory, snapshot_trajectory = attempt / "outputs/segment.trr", analysis / "trajectory.trr"
        snapshot_policy, report, analysis_record = analysis / "assembly-policy.json", analysis / "analysis.txt", analysis / "record.json"
        source_sha, selection_sha, policy_sha, analysis_sha = sha(source_record), sha(selection), sha(policy_path), sha(analysis_record)
        initial = {str(path.relative_to(base)): sha(path) for path in (source_record, source_capture, source_trajectory, snapshot_trajectory, snapshot_policy, report, analysis_record, selection, policy_path)}
        steps, _, frames = read_recorded_trr(source_trajectory)
        decoded_steps, _, decoded_frames = reference.read_g96(work / "wrapped.g96")
        decoder_error = float(np.max(np.abs(frames - decoded_frames)))
        if not np.array_equal(steps, decoded_steps) or decoder_error > 5.1e-9:
            raise ValueError("independent TRR decoder differs from recorded G96")
        whole = np.asarray([reference.reconstruct(frame, np.asarray([30.0] * 3)) for frame in frames])
        bond_distances = np.asarray([max(np.linalg.norm(frame[j] - frame[i]) for i, j in reference.BONDS) for frame in whole])
        link_distances = np.asarray([np.linalg.norm(frame[2] - frame[0]) for frame in whole])
        cases = []

        def analysis_command(attempt_path, selections, policy, output, record_pin, selection_pin, policy_pin):
            return [str(gumol), "offline-analysis", "--attempt", str(attempt_path), "--selections", str(selections), "--assembly-policy", str(policy), "--output", str(output), "--record-sha256", record_pin, "--selections-sha256", selection_pin, "--assembly-policy-sha256", policy_pin]

        def verify_command():
            return [str(gumol), "verify-offline-analysis", "--analysis", str(analysis), "--record-sha256", source_sha, "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha, "--analysis-record-sha256", analysis_sha]

        def geometry_failure(label, attempt_path, selections, policy, record_pin, selection_pin, expected_message, expected_step):
            output = base / f"analysis-{label}"
            policy_pin = sha(policy)
            result, exit_code = run(analysis_command(attempt_path, selections, policy, output, record_pin, selection_pin, policy_pin), expected_success=False, message=expected_message)
            if not output.is_dir() or (output / "analysis.txt").exists() or not (output / "record.json").is_file():
                raise ValueError("geometry failure published a report or lacks a failure record")
            failed = json.loads((output / "record.json").read_text())
            if failed["state"] != "failed" or expected_message not in failed["failure"] or failed["report"] is not None:
                raise ValueError("geometry failure record is inconsistent")
            sampled = partial_steps(output / "analysis.txt.tmp")
            if sampled != list(range(1, expected_step)):
                raise ValueError(f"geometry failure occurred at an unexpected frame: {sampled}")
            cases.append({"case": label, "outcome": "rejected", "exit_code": exit_code, "message": result["message"],
                          "expected_first_violation_step": expected_step, "temporary_report_steps": sampled,
                          "failed_record_sha256": sha(output / "record.json"), "temporary_report_sha256": sha(output / "analysis.txt.tmp"),
                          "published_report_exists": False, "policy_sha256": policy_pin})

        for label, distances, field, expected_message in (
            ("later-bond-bound", bond_distances, "bond", "bond is degenerate or exceeds the declared maximum"),
            ("later-link-bound", link_distances, "link", "assembly link is degenerate or exceeds its declared maximum")):
            bound, step, margin = choose_later_bound(distances)
            altered = reference.policy_value()
            if field == "bond":
                altered["max_bond_angstrom_bits"] = binary64_bits(bound)
            else:
                altered["links"][0]["max_distance_angstrom_bits"] = binary64_bits(bound)
            path = base / f"{label}-policy.json"
            path.write_text(json.dumps(altered, sort_keys=True) + "\n")
            geometry_failure(label, attempt, selection, path, source_sha, selection_sha, expected_message, step)
            cases[-1].update({"bound_angstrom": bound, "bound_bits": binary64_bits(bound), "minimum_distance_to_bound_angstrom": margin, "observed_distances_angstrom": distances.tolist()})

        for kind, expected_message in (("bond", "bond image is ambiguous at a half-cell boundary"), ("link", "assembly link has an ambiguous half-cell image")):
            directory = base / f"ambiguous-{kind}"
            directory.mkdir()
            fixture_inputs(directory, kind)
            input_names = ("fixture.prmtop", "fixture.inpcrd", "run.toml", "selections.toml", "policy.json")
            fixture_hashes = {name: sha(directory / name) for name in input_names}
            own_attempt = directory / "attempt"
            run([str(gumol), "isolated-run", "--capture-final", "--wrap-trajectory", "--run-id", f"ambiguous-{kind}", "--attempt-id", "1", "--attempt", str(own_attempt), str(directory / "run.toml")])
            own_record = sha(own_attempt / "record.json")
            verified, _ = run([str(gumol), "verify-diagnostic", "--attempt", str(own_attempt), "--capture", str(own_attempt / "capture.json"), "--record-sha256", own_record])
            if verified["detail"].get("record_digest_matched") is not True or verified["detail"].get("capture_bound_to_record") is not True:
                raise ValueError("ambiguous fixture capture verification failed")
            own_trr = own_attempt / "outputs/segment.trr"
            _, _, own_frames = read_recorded_trr(own_trr)
            other = 1 if kind == "bond" else 2
            delta = float(own_frames[0, other, 0] - own_frames[0, 0, 0])
            nearest = delta - round(delta / 30.0) * 30.0
            margin = 128 * np.finfo(float).eps * 30.0 * (3 if kind == "bond" else 9)
            separation_error = abs(abs(nearest) - 15.0)
            if separation_error >= margin:
                raise ValueError("binary32 recorded coordinates are not within the declared ambiguity margin")
            geometry_failure(f"ambiguous-{kind}", own_attempt, directory / "selections.toml", directory / "policy.json", own_record, fixture_hashes["selections.toml"], expected_message, 1)
            cases[-1].update({"fixture_input_sha256": fixture_hashes, "source_record_sha256": own_record,
                              "capture_sha256": sha(own_attempt / "capture.json"), "trajectory_sha256": sha(own_trr),
                              "first_frame_atom0_x_angstrom": float(own_frames[0, 0, 0]), "first_frame_other_atom_x_angstrom": float(own_frames[0, other, 0]),
                              "half_cell_separation_error_angstrom": separation_error, "algorithm_margin_angstrom": margin})

        wrong = "0" * 64
        for label, record_pin, policy_pin, message in (("wrong-record-pin", wrong, policy_sha, "completed record differs from supplied digest"), ("wrong-policy-pin", source_sha, wrong, "assembly policy differs from supplied digest")):
            output = base / f"analysis-{label}"
            result, code = run(analysis_command(attempt, selection, policy_path, output, record_pin, selection_sha, policy_pin), expected_success=False, message=message)
            if output.exists():
                raise ValueError("invalid pin created an analysis directory")
            cases.append({"case": label, "outcome": "rejected", "exit_code": code, "message": result["message"], "output_directory_exists": False})

        for label, switch, message in (("wrong-verifier-policy-pin", "--assembly-policy-sha256", "assembly policy differs from supplied digest"), ("wrong-verifier-analysis-pin", "--analysis-record-sha256", "analysis record differs from supplied digest")):
            command = verify_command()
            command[command.index(switch) + 1] = wrong
            result, code = run(command, expected_success=False, message=message)
            cases.append({"case": label, "outcome": "rejected", "exit_code": code, "message": result["message"]})

        for label, path in (("source-trajectory-tamper", source_trajectory), ("offline-trajectory-tamper", snapshot_trajectory), ("offline-policy-tamper", snapshot_policy)):
            original = path.read_bytes()
            changed = bytearray(original)
            if label.endswith("trajectory-tamper"):
                changed[len(changed) // 2] ^= 1
            else:
                changed.extend(b" ")
            try:
                path.write_bytes(changed)
                mutated_sha = sha(path)
                if label == "source-trajectory-tamper":
                    output = base / "analysis-tampered-source"
                    result, code = run(analysis_command(attempt, selection, policy_path, output, source_sha, selection_sha, policy_sha), expected_success=False)
                    if output.exists() or not any(word in result["message"].lower() for word in ("trajectory", "segment")):
                        raise ValueError("tampered source was not rejected before creating the analysis")
                else:
                    result, code = run(verify_command(), expected_success=False)
                    expected_word = "trajectory" if label == "offline-trajectory-tamper" else "policy"
                    if expected_word not in result["message"].lower():
                        raise ValueError("tampered snapshot was rejected for an unexpected reason")
                cases.append({"case": label, "outcome": "rejected", "exit_code": code, "message": result["message"],
                              "original_sha256": hashlib.sha256(original).hexdigest(), "altered_sha256": mutated_sha})
            finally:
                path.write_bytes(original)
            if sha(path) != hashlib.sha256(original).hexdigest():
                raise ValueError("failed to restore tampered fixture bytes")
            run(verify_command())
            cases[-1]["restored_verification_passed"] = True
        run(verify_command())
        if any(sha(base / name) != digest for name, digest in initial.items()):
            raise ValueError("positive-control record or artifact was not restored")
        return {"positive_control_status": positive["status"], "positive_control_json_sha256": sha(positive_json),
                "gromacs_actual_binary_sha256": positive["gromacs_actual_binary_sha256"],
                "gromacs_library_sha256": positive["gromacs_library_sha256"], "gromacs_version": positive["gromacs_version"],
                "positive_component_crossings": positive["component_crossings"],
                "positive_captured_bundles_identical": positive["validation"]["captured_bundles_identical"],
                "positive_offline_verification_all_pins_matched": positive["validation"]["offline_verification_all_pins_matched"],
                "positive_source_record_sha256": source_sha, "positive_analysis_record_sha256": analysis_sha,
                "positive_trajectory_sha256": sha(source_trajectory), "positive_report_sha256": sha(report),
                "independent_decoder_maximum_error_angstrom": decoder_error,
                "positive_control_artifact_sha256": initial, "cases": cases, "commands": commands, "command_log_sha256": logs}

    if args.work_dir:
        retained = str(args.work_dir.resolve())
        outcome = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-wrapped-failures-") as temporary:
            outcome = evaluate(Path(temporary) / "fixture")
    if sha(gumol) != gumol_sha or sha(gmx) != gmx_sha or any(sha(ROOT / name) != value for name, value in source_hashes.items()):
        raise ValueError("source or executable changed during failure checks")
    result = {"schema_version": 1, "status": "passed", "purpose": "wrapped multiaxis offline-analysis geometry and integrity rejection checks",
              "input_sha256": source_hashes, "gumol_executable_sha256": gumol_sha, "gromacs_launcher_sha256": gmx_sha,
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "python_version": sys.version.split()[0], "numpy_version": np.__version__, "execution_environment": reference.THREADS,
              "temporary_artifact_directory": retained, "result": outcome,
              "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_wrapped_failure_paths.py", "--gumol", "target/release/gumol", "--gmx", "PATH_TO_PINNED_GMX_D"],
              "limitations": "Synthetic fixtures and locally calculated pins; ambiguous captures are separate near-static fixtures. No continuous no-jump, authenticated provenance or study validation."}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
