#!/usr/bin/env python3
"""Compare fitted RMSF for controlled synthetic displacement amplitudes."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

import diagnose_gromacs_rmsf_precision as precision
import reproduce_gromacs_rmsf_moments as pinned
import validate_assembly_gromacs as earlier
from validate_whole_molecule_gromacs import read_gro

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIXTURE = HERE / "fixtures/rmsf_amplitude_probe.json"
PROTOCOL = HERE / "gates/20261107/assembly-imaging/RMSF_AMPLITUDE_PROTOCOL.md"
TRACE = HERE / "rmsf_amplitude_trace.cpp"
RUST = ROOT / "examples/rmsf_amplitude_probe.rs"
RELATIVE_FLOOR = 1e-12
RELATIVE_LIMIT = 0.01
GUMOL_ABS_LIMIT = 1e-8


def make_frames(fixture, amplitude, count):
    reference = np.asarray(fixture["reference"], dtype=float)
    translation = np.asarray(fixture["translation_on_odd_frames"], dtype=float)
    coefficients = fixture["displacement_coefficients"]
    atom, axis = fixture["moving_atom_zero_based"], fixture["displacement_axis"]
    if reference.shape != (6, 3) or translation.shape != (3,) or len(coefficients) != 5 or atom != 5 or axis != 2:
        raise ValueError("unexpected probe fixture")
    frames = []
    for step in range(count):
        frame = reference.copy() + (translation if step % 2 else 0)
        frame[atom, axis] += amplitude * coefficients[step % len(coefficients)]
        frames.append(frame)
    return np.asarray(frames)


def stable_rmsf(frames, reference):
    """Independent equal-weight NumPy SVD alignment and centered residuals."""
    ref = reference - reference.mean(axis=0)
    aligned = []
    singular_values = []
    for frame in frames:
        centered = frame - frame.mean(axis=0)
        left, singular, right = np.linalg.svd(centered.T @ ref)
        singular_values.append(float(singular[-1]))
        if singular[-1] < 1e-8:
            raise ValueError("fit is geometrically degenerate")
        correction = np.eye(3)
        correction[2, 2] = 1.0 if np.linalg.det(left @ right) >= 0 else -1.0
        aligned.append(centered @ left @ correction @ right)
    aligned = np.asarray(aligned)
    offsets = aligned - aligned[:1]
    residuals = offsets - offsets.mean(axis=0)
    return np.sqrt(np.mean(np.sum(residuals * residuals, axis=2), axis=0)), min(singular_values)


def compare_values(values, reference):
    values = np.asarray(values, dtype=float)
    reference = np.asarray(reference, dtype=float)
    if values.shape != (6,) or reference.shape != (6,) or not np.isfinite(reference).all():
        raise ValueError("invalid comparison values")
    finite = np.isfinite(values)
    absolute = np.abs(values - reference)
    relative = np.divide(absolute, reference, out=np.full(6, np.nan), where=reference > RELATIVE_FLOOR)
    return {"values_angstrom": [float(x) if np.isfinite(x) else None for x in values],
            "nonfinite_atoms_zero_based": np.flatnonzero(~finite).tolist(),
            "absolute_errors_angstrom": [float(x) if np.isfinite(x) else None for x in absolute],
            "relative_errors": [float(x) if np.isfinite(x) else None for x in relative],
            "atoms_over_one_percent_zero_based": np.flatnonzero(relative > RELATIVE_LIMIT).tolist(),
            "maximum_finite_absolute_error_angstrom": float(np.max(absolute[finite])) if finite.any() else None}


def parse_rows(path):
    rows = [line.split() for line in path.read_text().splitlines()]
    if len(rows) != 6 or any(len(row) != 2 or int(row[0]) != i + 1 for i, row in enumerate(rows)):
        raise ValueError("RMSF output rows or atom order differ")
    return np.asarray([float(row[1]) * 10.0 for row in rows])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new directory for retained artifacts")
    args = parser.parse_args()
    env = {**os.environ, "OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"}
    for key in ("LD_PRELOAD", "LD_LIBRARY_PATH", "LD_AUDIT", "LD_DEBUG", "GUMOL_RMSF_OUTPUT_TRACE"):
        env.pop(key, None)
    gmx = args.gmx.resolve(strict=True)
    version = subprocess.check_output([str(gmx), "--version"], env=env, stderr=subprocess.STDOUT, text=True)
    executable = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(earlier.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = executable.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if precision.sha256(executable) != expected or "Precision:           double" not in version or executable.parent.name != "bin.AVX2_256" or precision.sha256(library) != pinned.LIBRARY_SHA256:
        raise ValueError("GROMACS is not the pinned double-precision AVX2 binary and library")
    dependencies = subprocess.check_output(["ldd", str(executable)], env=env, text=True)
    lines = [line.strip() for line in dependencies.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(lines) != 1 or Path(lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("dynamic loader resolves an unexpected GROMACS library")
    sources = [FIXTURE, PROTOCOL, TRACE, RUST, Path(__file__).resolve(), Path(precision.__file__).resolve(),
               Path(pinned.__file__).resolve(), Path(earlier.__file__).resolve(), HERE / "validate_whole_molecule_gromacs.py",
               earlier.ENVIRONMENT, ROOT / "gumol-sim/src/analysis/mod.rs", ROOT / "gumol-sim/src/analysis/geometry.rs",
               ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "Cargo.toml", ROOT / "Cargo.lock"]
    hashes = {str(path.relative_to(ROOT)): precision.sha256(path) for path in sources}
    launcher_hash = precision.sha256(gmx)
    subprocess.run(["cargo", "build", "--quiet", "--example", "rmsf_amplitude_probe"], cwd=ROOT, env=env, check=True)
    metadata = json.loads(subprocess.check_output(["cargo", "metadata", "--no-deps", "--format-version", "1"], cwd=ROOT, env=env, text=True))
    gumol = Path(metadata["target_directory"]) / "debug/examples/rmsf_amplitude_probe"
    gumol_hash = precision.sha256(gumol)
    fixture = json.loads(FIXTURE.read_text())
    if fixture["cell"] != [20.0] * 3 or fixture["mass"] != 12.0 or fixture["frame_counts"] != [2, 5, 20] or fixture["amplitudes_angstrom"] != [0, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1]:
        raise ValueError("fixture differs from declared protocol")
    reference = np.asarray(fixture["reference"], dtype=float)

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        compile_cmd = ["g++", "-shared", "-fPIC", "-O2", str(TRACE), "-o", str(base / "trace.so"), "-ldl"]
        subprocess.run(compile_cmd, check=True, capture_output=True, text=True)
        common_fixture = {"cell": fixture["cell"], "mass": fixture["mass"]}
        case = {"reference_whole": fixture["reference"], "frames": [fixture["reference"], fixture["reference"]]}
        earlier.fixture_inputs(case, common_fixture, base)
        decoded_reference = read_gro(base / "reference.gro", 6, 1)[0]
        if not np.allclose(decoded_reference, reference, atol=1e-12, rtol=0):
            raise ValueError("GROMACS reference differs from common reference")
        commands = []

        def run(arguments, stdin="", extra_env=None):
            commands.append(["gmx_d", *arguments])
            process = subprocess.run([str(gmx), *arguments], input=stdin, cwd=base, env={**env, **(extra_env or {})}, capture_output=True, text=True)
            (base / f"command-{len(commands):03d}.log").write_text(process.stdout + "\n" + process.stderr)
            if process.returncode:
                raise RuntimeError(f"GROMACS failed: {arguments}\n{process.stderr}")

        run(["grompp", "-f", "fixture.mdp", "-c", "reference.gro", "-p", "fixture.top", "-o", "fixture.tpr", "-po", "mdout.mdp"])
        cases = []
        for amplitude in fixture["amplitudes_angstrom"]:
            for count in fixture["frame_counts"]:
                name = f"a{amplitude:.0e}-n{count}"
                frames = make_frames(fixture, amplitude, count)
                if not np.isfinite(frames).all() or np.any(frames <= 0) or np.any(frames >= 20):
                    raise ValueError("frame escaped the primary box")
                source = base / f"{name}.g96"
                source.write_text("".join(precision.g96_frame(frame, i) for i, frame in enumerate(frames)))
                decoded = precision.read_g96(source, count, 6)
                serialization_error = float(np.max(np.abs(decoded - frames)))
                if serialization_error > 5.1e-9:
                    raise ValueError("G96 serialization exceeds its declared precision")
                if any(np.linalg.norm(frame[i + 1] - frame[i]) >= 10 for frame in decoded for i in (0, 2, 4)):
                    raise ValueError("a bonded pair could require periodic reconstruction")
                motion = decoded[1, 5, 2] - decoded[0, 5, 2]
                if (amplitude and (motion <= 0 or abs(motion - amplitude) > 6e-9)) or (not amplitude and motion != 0):
                    raise ValueError("declared non-rigid displacement was lost or altered in serialization")
                trajectory, roundtrip = base / f"{name}.trr", base / f"{name}-roundtrip.g96"
                run(["trjconv", "-f", source.name, "-s", "fixture.tpr", "-o", trajectory.name, "-pbc", "none", "-novel"], "0\n")
                header = precision.trr_precision(trajectory, 6)
                if header["real_bytes"] != 8:
                    raise ValueError("trajectory is not double precision")
                run(["trjconv", "-f", trajectory.name, "-s", "fixture.tpr", "-o", roundtrip.name, "-pbc", "none", "-novel"], "0\n")
                returned = precision.read_g96(roundtrip, count, 6)
                if not np.array_equal(decoded, returned):
                    raise ValueError("TRR roundtrip changed recorded positions or ordering")
                baseline, traced, output_trace = base / f"{name}-baseline.xvg", base / f"{name}-traced.xvg", base / f"{name}-unrounded.txt"
                arguments = ["rmsf", "-f", trajectory.name, "-s", "fixture.tpr", "-xvg", "none", "-fit"]
                run([*arguments, "-o", baseline.name], "0\n")
                run([*arguments, "-o", traced.name], "0\n", {"LD_PRELOAD": str(base / "trace.so"), "GUMOL_RMSF_OUTPUT_TRACE": str(output_trace)})
                if baseline.read_bytes() != traced.read_bytes():
                    raise ValueError("instrumentation changed the RMSF text output")
                printed, full = parse_rows(baseline), parse_rows(output_trace)
                if not np.array_equal(np.isfinite(printed), np.isfinite(full)) or np.any(np.abs(printed[np.isfinite(full)] - full[np.isfinite(full)]) > 0.0005000001):
                    raise ValueError("captured RMSF differs from the ordinary output beyond text precision")
                expected_rmsf, singular = stable_rmsf(decoded, decoded_reference)
                input_data = json.dumps({"reference": decoded_reference.tolist(), "frames": decoded.tolist()}, allow_nan=False)
                result = subprocess.run([str(gumol)], input=input_data, cwd=ROOT, env=env, capture_output=True, text=True, check=True)
                gumol_values = json.loads(result.stdout)["rmsf_angstrom"]
                gumol_comparison = compare_values(gumol_values, expected_rmsf)
                gmx_comparison = compare_values(full, expected_rmsf)
                cases.append({"amplitude_angstrom": amplitude, "frames": count, "decoded_first_displacement_angstrom": float(motion),
                              "maximum_g96_serialization_error_angstrom": serialization_error,
                              "minimum_fit_covariance_singular_value_angstrom2": singular, "trr_header": header,
                              "reference_rmsf_angstrom": expected_rmsf.tolist(), "gumol": gumol_comparison, "gromacs": gmx_comparison,
                              "gromacs_printed_rows": baseline.read_text().splitlines(),
                              "input_sha256": {p.name: precision.sha256(p) for p in (source, trajectory, roundtrip)},
                              "output_sha256": {p.name: precision.sha256(p) for p in (baseline, traced, output_trace)}})
        return cases, commands, {p.name: precision.sha256(p) for p in sorted(base.glob("command-*.log"))}, {p.name: precision.sha256(p) for p in (base / "trace.so", base / "fixture.tpr", base / "fixture.mdp", base / "fixture.top", base / "reference.gro")}, compile_cmd

    if args.work_dir:
        retained = str(args.work_dir.resolve())
        cases, commands, logs, artifacts, compiler_cmd = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-rmsf-amplitudes-") as temporary:
            cases, commands, logs, artifacts, compiler_cmd = evaluate(Path(temporary) / "fixture")
    if precision.sha256(gmx) != launcher_hash or precision.sha256(executable) != expected or precision.sha256(library) != pinned.LIBRARY_SHA256 or precision.sha256(gumol) != gumol_hash or any(precision.sha256(ROOT / name) != value for name, value in hashes.items()):
        raise ValueError("source or binary changed during comparison")
    gumol_passed = all(not item["gumol"]["nonfinite_atoms_zero_based"] and item["gumol"]["maximum_finite_absolute_error_angstrom"] <= GUMOL_ABS_LIMIT for item in cases)
    gmx_nonfinite = sum(bool(item["gromacs"]["nonfinite_atoms_zero_based"]) for item in cases)
    gmx_relative = sum(bool(item["gromacs"]["atoms_over_one_percent_zero_based"]) for item in cases)
    gmx_discrepant = sum(bool(item["gromacs"]["nonfinite_atoms_zero_based"] or item["gromacs"]["atoms_over_one_percent_zero_based"]) for item in cases)
    record = {"schema_version": 1, "status": "completed" if gumol_passed else "partial", "purpose": "synthetic fitted RMSF amplitude and frame-count diagnostic",
              "status_meaning": "Diagnostic execution and Gumol tolerance; GROMACS discrepancies are findings, not a cross-engine pass.",
              "summary": {"conditions": len(cases), "gromacs_conditions_with_nonfinite": gmx_nonfinite,
                          "gromacs_conditions_with_relative_error_above_one_percent": gmx_relative,
                          "gromacs_conditions_with_either_discrepancy": gmx_discrepant,
                          "maximum_gumol_absolute_error_angstrom": max(item["gumol"]["maximum_finite_absolute_error_angstrom"] for item in cases if item["gumol"]["maximum_finite_absolute_error_angstrom"] is not None)},
              "input_sha256": hashes, "artifact_sha256": artifacts, "gromacs_executable_sha256": expected,
              "gromacs_library_sha256": pinned.LIBRARY_SHA256, "gromacs_launcher_sha256": launcher_hash, "gromacs_version": version,
              "gumol_example_sha256": gumol_hash, "compiler": subprocess.check_output(["g++", "--version"], text=True).splitlines()[0],
              "gumol_build_command": ["cargo", "build", "--quiet", "--example", "rmsf_amplitude_probe"],
              "execution_environment": {"OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"},
              "rustc": subprocess.check_output(["rustc", "--version"], text=True).strip(), "python": sys.version.split()[0], "numpy": np.__version__,
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "gumol_absolute_tolerance_angstrom": GUMOL_ABS_LIMIT, "relative_error_floor_angstrom": RELATIVE_FLOOR, "relative_error_limit": RELATIVE_LIMIT,
              "commands": commands, "compile_trace_command": compiler_cmd, "command_log_sha256": logs,
              "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/compare_rmsf_amplitudes.py", "--gmx", "PATH_TO_PINNED_GMX_D"],
              "temporary_artifact_directory": retained, "cases": cases,
              "limitations": "Static synthetic compact six-atom input, one deformation direction and three frame counts; no universal threshold or study/dynamics validation. GROMACS pre-format capture is specific to the recorded binary and call site."}
    print(json.dumps(record, indent=2, allow_nan=False))
    return 0 if gumol_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
