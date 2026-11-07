#!/usr/bin/env python3
"""Probe fitted RMSF across frame counts and trajectory representations."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile

import numpy as np

import validate_assembly_gromacs as previous
from validate_whole_molecule_gromacs import read_gro


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROTOCOL = HERE / "gates/20261107/assembly-imaging/RMSF_DIAGNOSTIC_PROTOCOL.md"
COUNTS = [1, 2, 3, 5, 10, 20, 100]
TOLERANCE = 0.002
THREAD_ENV = {"OMP_NUM_THREADS": "1"}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def g96_frame(positions, step):
    lines = ["TITLE", "rigid diagnostic", "END", "TIMESTEP", f"{step:15d}{float(step):15.6f}", "END", "POSITIONRED"]
    lines.extend("".join(f"{value / 10.0:15.9f}" for value in atom) for atom in positions)
    lines.extend(["END", "BOX", "".join(f"{2.0:15.9f}" for _ in range(3)), "END"])
    return "\n".join(lines) + "\n"


def read_g96(path, frames, atoms):
    """Read the simple POSITIONRED G96 layout used by this diagnostic."""
    lines = path.read_text().splitlines()
    positions, steps, times = [], [], []
    for index, line in enumerate(lines):
        if line.strip() == "TIMESTEP":
            fields = lines[index + 1].split()
            if len(fields) != 2:
                raise ValueError("invalid G96 timestep")
            steps.append(int(fields[0]))
            times.append(float(fields[1]))
        if line.strip() == "POSITIONRED":
            rows = lines[index + 1:index + atoms + 1]
            if len(rows) != atoms or index + atoms + 1 >= len(lines) or lines[index + atoms + 1].strip() != "END":
                raise ValueError("invalid G96 position block")
            values = [[float(value) * 10.0 for value in row.split()] for row in rows]
            if any(len(row) != 3 for row in values):
                raise ValueError("invalid G96 position row")
            positions.append(values)
    array = np.asarray(positions)
    if array.shape != (frames, atoms, 3) or steps != list(range(frames)) or not np.isfinite(array).all() or not np.isfinite(times).all() or not np.allclose(times, np.arange(frames), atol=1e-8, rtol=0):
        raise ValueError("G96 frame count, time order or coordinates differ")
    return array


def trr_precision(path, atoms):
    """Inspect the first XDR header's position and box byte counts."""
    data = path.read_bytes()
    if len(data) < 80:
        raise ValueError("TRR is too short")
    magic, capacity, length = struct.unpack_from(">3i", data)
    if magic != 1993 or length != 12 or capacity != 13 or data[12:24] != b"GMX_trn_file":
        raise ValueError("unexpected TRR header")
    header = struct.unpack_from(">13i", data, 24)
    box_bytes, position_bytes, recorded_atoms = header[2], header[7], header[10]
    if recorded_atoms != atoms or box_bytes not in (36, 72) or position_bytes not in (atoms * 12, atoms * 24):
        raise ValueError("unexpected TRR data sizes")
    if (box_bytes == 72) != (position_bytes == atoms * 24):
        raise ValueError("inconsistent TRR precision")
    return {"natoms": recorded_atoms, "box_bytes": box_bytes, "position_bytes": position_bytes,
            "real_bytes": position_bytes // (3 * atoms)}


def fitted_rmsf(frames, reference):
    centered_reference = reference - reference.mean(axis=0)
    aligned = []
    for frame in frames:
        centered = frame - frame.mean(axis=0)
        left, singular, right = np.linalg.svd(centered.T @ centered_reference)
        if singular[-1] < 1e-12:
            raise ValueError("degenerate fit in diagnostic")
        correction = np.eye(3)
        correction[2, 2] = 1.0 if np.linalg.det(left @ right) >= 0 else -1.0
        aligned.append(centered @ left @ correction @ right)
    aligned = np.asarray(aligned)
    mean = aligned.mean(axis=0)
    return np.sqrt(np.mean(np.sum((aligned - mean) ** 2, axis=2), axis=0))


def check_frame_count(summary, count):
    frame_counts = re.findall(r"(?m)^\s*Coords\s+(\d+)(?:\s|$)", summary)
    atom_counts = re.findall(r"(?m)^\s*# Atoms\s+(\d+)\s*$", summary)
    if frame_counts != [str(count)] or atom_counts != ["6"]:
        raise ValueError("GROMACS reported an unexpected atom or frame count")


def diagnostic_is_partial(runs):
    return any(run["measures"][mode]["status"] != "finite" or (mode == "fit" and not run["measures"][mode]["comparison"]["within_limit"]) for run in runs for mode in ("fit", "nofit"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new temporary directory to retain diagnostic files")
    args = parser.parse_args()
    gmx = args.gmx.resolve(strict=True)
    version = subprocess.check_output([str(gmx), "--version"], stderr=subprocess.STDOUT, text=True)
    executable = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(previous.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    if sha256(executable) != expected or "Precision:           double" not in version:
        raise ValueError("GROMACS is not the pinned double-precision binary")
    inputs = [PROTOCOL, previous.FIXTURE, previous.ENVIRONMENT, Path(__file__).resolve(), Path(previous.__file__).resolve(), HERE / "validate_whole_molecule_gromacs.py"]
    input_hashes = {path: sha256(path) for path in inputs}
    launcher_hash = sha256(gmx)
    fixture = json.loads(previous.FIXTURE.read_text())
    case = next(case for case in fixture["cases"] if case["id"] == "star_policy_probe")
    env = {**os.environ, **THREAD_ENV}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        previous.fixture_inputs(case, fixture, base)
        baseline_inputs = {name: sha256(base / name) for name in ("wrapped.gro", "reference.gro", "fixture.top", "fixture.mdp")}
        commands = []
        def run(arguments, stdin="", *, required=True):
            commands.append(["gmx_d", *arguments])
            result = subprocess.run([str(gmx), *arguments], input=stdin, cwd=base, env=env, capture_output=True, text=True)
            log = base / f"command-{len(commands):03d}-{arguments[0]}.log"
            log.write_text(result.stdout + "\n" + result.stderr)
            if required and result.returncode:
                raise RuntimeError(f"GROMACS command failed: {arguments}\n{result.stdout}\n{result.stderr}")
            return result
        run(["grompp", "-f", "fixture.mdp", "-c", "reference.gro", "-p", "fixture.top", "-o", "fixture.tpr", "-po", "mdout.mdp"])
        run(["trjconv", "-f", "wrapped.gro", "-s", "fixture.tpr", "-o", "whole.gro", "-pbc", "whole"], "0\n")
        run(["trjconv", "-f", "whole.gro", "-s", "fixture.tpr", "-o", "cluster.gro", "-pbc", "cluster"], "0\n0\n")
        cluster = read_gro(base / "cluster.gro", 6, 2)
        displacement = cluster[1] - cluster[0]
        if not np.allclose(displacement, displacement[0], atol=1e-10, rtol=0):
            raise ValueError("original clustered frames are not rigidly translated")
        reference = np.asarray(case["reference_whole"], dtype=float)
        runs = []
        for count in COUNTS:
            low_frames = np.asarray([cluster[step % 2] for step in range(count)])
            high_frames = low_frames.copy()
            high_frames[1::2] += [0.0001, -0.0002, 0.0003]
            for kind in ("gro", "g96", "trr", "g96-matched", "trr-matched"):
                basename = f"n{count}-{kind}"
                if kind == "gro":
                    path = base / f"{basename}.gro"
                    path.write_text("".join(previous.gro_frame(frame, fixture["cell"], i) for i, frame in enumerate(low_frames)))
                    expected_frames = low_frames
                    format_info = {"format": "GRO", "coordinate_decimal_places_nm": 3}
                    decoded = read_gro(path, 6, count)
                else:
                    matched = kind.endswith("-matched")
                    intended_frames = low_frames if matched else high_frames
                    path = base / f"{basename}.g96"
                    path.write_text("".join(g96_frame(frame, i) for i, frame in enumerate(intended_frames)))
                    source_g96_sha = sha256(path)
                    expected_frames = intended_frames
                    format_info = {"format": "G96", "coordinate_decimal_places_nm": 9, "matched_gro_coordinates": matched}
                    decoded = read_g96(path, count, 6)
                    if kind.startswith("trr"):
                        converted = base / f"{basename}.trr"
                        run(["trjconv", "-f", path.name, "-s", "fixture.tpr", "-o", converted.name, "-pbc", "none", "-novel"], "0\n")
                        path = converted
                        format_info = {"format": "TRR from G96", "source_coordinate_decimal_places_nm": 9, "matched_gro_coordinates": matched, "source_g96_sha256": source_g96_sha, "trr_header": trr_precision(path, 6)}
                        if format_info["trr_header"]["real_bytes"] != 8:
                            raise ValueError("TRR output is not double precision")
                        roundtrip = base / f"{basename}-roundtrip.g96"
                        run(["trjconv", "-f", path.name, "-s", "fixture.tpr", "-o", roundtrip.name, "-pbc", "none", "-novel"], "0\n")
                        decoded = read_g96(roundtrip, count, 6)
                        format_info["roundtrip_g96_sha256"] = sha256(roundtrip)
                input_error = float(np.max(np.abs(decoded - expected_frames)))
                if not np.isfinite(input_error) or input_error > 1e-8:
                    raise ValueError("trajectory representation differs from the intended coordinates")
                format_info["max_decoded_coordinate_error_angstrom"] = input_error
                expected_rmsf = fitted_rmsf(expected_frames, reference)
                checked = run(["check", "-f", path.name])
                summary = checked.stdout + "\n" + checked.stderr
                check_frame_count(summary, count)
                measures = {}
                for fit in (True, False):
                    name = "fit" if fit else "nofit"
                    output = base / f"{basename}-{name}.xvg"
                    result = run(["rmsf", "-f", path.name, "-s", "fixture.tpr", "-o", output.name, "-xvg", "none", "-fit" if fit else "-nofit"], "0\n", required=False)
                    if result.returncode or not output.exists():
                        measures[name] = {"status": "command-error", "exit_code": result.returncode}
                        continue
                    values = previous.read_rmsf(output, 6, allow_nonfinite=True)
                    finite = np.isfinite(values)
                    comparison = None
                    if fit and finite.all():
                        difference = float(np.max(np.abs(values - expected_rmsf)))
                        comparison = {"max_absolute_difference_angstrom": difference, "within_limit": difference <= TOLERANCE}
                    measures[name] = {"status": "finite" if finite.all() else "nonfinite", "exit_code": result.returncode,
                                      "values_angstrom": [float(value) if np.isfinite(value) else None for value in values],
                                      "nonfinite_atoms": np.flatnonzero(~finite).tolist(),
                                      "comparison": comparison, "output_sha256": sha256(output),
                                      "xvg_rows_as_written": output.read_text().splitlines()}
                runs.append({"frames": count, "post_observation_control": kind.endswith("-matched"), "input": format_info, "input_sha256": sha256(path),
                             "reference_rmsf_angstrom": expected_rmsf.tolist(), "measures": measures})
        if any(sha256(base / name) != digest for name, digest in baseline_inputs.items()):
            raise ValueError("baseline input changed during the diagnostic")
        baseline_outputs = {name: sha256(base / name) for name in ("fixture.tpr", "mdout.mdp", "whole.gro", "cluster.gro")}
        return runs, commands, {path.name: sha256(path) for path in sorted(base.glob("command-*.log"))}, baseline_inputs, baseline_outputs

    if args.work_dir:
        runs, commands, logs, baseline_inputs, baseline_outputs = evaluate(args.work_dir.resolve())
        retained = str(args.work_dir.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="gumol-gmx-rmsf-") as temporary:
            runs, commands, logs, baseline_inputs, baseline_outputs = evaluate(Path(temporary) / "fixture")
        retained = None
    if sha256(executable) != expected or sha256(gmx) != launcher_hash or any(sha256(path) != digest for path, digest in input_hashes.items()):
        raise ValueError("an executable or source changed during the diagnostic")
    partial = diagnostic_is_partial(runs)
    record = {
        "schema_version": 1, "status": "partial" if partial else "passed", "purpose": "GROMACS fitted RMSF frame-count and format diagnostic",
        "protocol_sha256": sha256(PROTOCOL), "prospective_protocol_prefix_sha256": hashlib.sha256(PROTOCOL.read_text().split("\n## Post-observation matched-coordinate controls\n", 1)[0].encode()).hexdigest(), "fixture_sha256": sha256(previous.FIXTURE),
        "reference_script_sha256": sha256(Path(__file__).resolve()), "earlier_harness_sha256": sha256(Path(previous.__file__).resolve()),
        "gro_reader_sha256": sha256(HERE / "validate_whole_molecule_gromacs.py"),
        "gromacs_launcher_sha256": launcher_hash, "gromacs_actual_binary_sha256": expected, "gromacs_version": version,
        "gromacs_environment_record_sha256": sha256(previous.ENVIRONMENT), "numpy_version": np.__version__, "python_version": sys.version.split()[0],
        "frame_counts": COUNTS, "limits": {"fitted_rmsf_angstrom": TOLERANCE},
        "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
        "high_precision_extra_translation_angstrom": [0.0001, -0.0002, 0.0003], "execution_environment": THREAD_ENV,
        "baseline_input_sha256": baseline_inputs, "baseline_output_sha256": baseline_outputs,
        "runs": runs, "commands": commands, "command_log_sha256": logs, "temporary_artifact_directory": retained,
        "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/diagnose_gromacs_rmsf_precision.py", "--gmx", "PATH_TO_PINNED_GMX_D"],
        "limitations": "Repeated rigid translations on a six-atom synthetic fixture; no claim about internal GROMACS cause, molecular dynamics, study models, forces or production readiness.",
    }
    print(json.dumps(record, indent=2, allow_nan=False))
    return 1 if partial else 0


if __name__ == "__main__":
    raise SystemExit(main())
