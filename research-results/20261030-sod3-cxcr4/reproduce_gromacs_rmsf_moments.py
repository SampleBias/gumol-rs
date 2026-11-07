#!/usr/bin/env python3
"""Reproduce the upstream RMSF moment calculation from fitted coordinates."""

import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

import numpy as np

import diagnose_gromacs_rmsf_precision as precision
import validate_assembly_gromacs as previous
from validate_whole_molecule_gromacs import read_gro

HERE = Path(__file__).resolve().parent
PROTOCOL = HERE / "gates/20261107/assembly-imaging/RMSF_SOURCE_PROTOCOL.md"
TRACE = HERE / "rmsf_fit_trace.cpp"
ARCHIVE_SHA256 = "fecf06b186cddb942cfb42ee8da5f3eb2b9993e6acc0a2f18d14ac0b014424f3"
SOURCE_SHA256 = "feb72d50ab737575fa6fb7250f19ba417664a0ddd9717c8c882134547d955974"
LIBRARY_SHA256 = "8fc2b8c3a1ca0898bfdc2389ad8cbe5f2374ca8a785797068158f2c00c5c8899"
SOURCE_MEMBER = "gromacs-2024.5/src/gromacs/gmxana/gmx_rmsf.cpp"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_trace(path, count, atoms):
    lines = iter(path.read_text().splitlines())
    frames = []
    for _ in range(count):
        if next(lines, None) != f"frame {atoms}":
            raise ValueError("missing or malformed fitted frame")
        frame = []
        for atom in range(atoms):
            fields = next(lines, "").split()
            if len(fields) != 4 or fields[0] != str(atom):
                raise ValueError("missing or malformed fitted atom")
            frame.append([float(value) for value in fields[1:]])
        frames.append(frame)
    if next(lines, None) is not None:
        raise ValueError("unexpected additional fitted frame")
    result = np.asarray(frames, dtype=float)
    if result.shape != (count, atoms, 3) or not np.isfinite(result).all():
        raise ValueError("invalid fitted coordinates")
    return result


def moments(frames, fma):
    """Reproduce the pinned AVX2 binary's fused per-axis arithmetic."""
    count, atoms, _ = frames.shape
    if not count or not atoms or not np.isfinite(frames).all():
        raise ValueError("invalid frames")
    result = []
    inverse = 1.0 / count
    for atom in range(atoms):
        sums = [0.0] * 3
        squares = [0.0] * 3
        for frame in frames:
            for axis in range(3):
                value = float(frame[atom, axis])
                sums[axis] += value
                squares[axis] = fma(value, value, squares[axis])
        mean = [value * inverse for value in sums]
        diagonal = [fma(squares[d], inverse, -(mean[d] * mean[d])) for d in range(3)]
        variance = (diagonal[0] + diagonal[1]) + diagonal[2]
        # Differences from a frame of reference keep the residual close to zero.
        anchor = frames[0, atom]
        offsets = frames[:, atom, :] - anchor
        offset_mean = offsets.mean(axis=0)
        centered_variance = float(np.mean(np.sum((offsets - offset_mean) ** 2, axis=1)))
        result.append({"mean_nm": mean, "sum_squares_nm2": squares,
                       "moment_diagonal_nm2": diagonal, "moment_trace_nm2": variance,
                       "centered_variance_nm2": centered_variance})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--source-archive", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new directory to retain generated artifacts")
    args = parser.parse_args()
    archive = args.source_archive.read_bytes()
    if digest(archive) != ARCHIVE_SHA256:
        raise ValueError("unexpected upstream release archive")
    with tarfile.open(args.source_archive, "r:gz") as tar:
        source = tar.extractfile(SOURCE_MEMBER).read()
    if digest(source) != SOURCE_SHA256:
        raise ValueError("unexpected release source file")
    env = {**os.environ, "OMP_NUM_THREADS": "1"}
    for key in ("LD_PRELOAD", "LD_LIBRARY_PATH", "LD_AUDIT", "LD_DEBUG", "GUMOL_RMSF_FIT_TRACE", "GUMOL_RMSF_SQRT_TRACE"):
        env.pop(key, None)
    gmx = args.gmx.resolve(strict=True)
    version = subprocess.check_output([str(gmx), "--version"], env=env, stderr=subprocess.STDOUT, text=True)
    executable = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(previous.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    if precision.sha256(executable) != expected or "Precision:           double" not in version:
        raise ValueError("GROMACS is not the pinned double-precision binary")
    variant = executable.parent.name.removeprefix("bin.")
    library = executable.parent.parent / f"lib.{variant}" / "libgromacs_d.so.9.0.0"
    library_hash = precision.sha256(library)
    if variant != "AVX2_256" or library_hash != LIBRARY_SHA256:
        raise ValueError("GROMACS library is not the pinned AVX2 build")
    dependencies = subprocess.check_output(["ldd", str(executable)], env=env, text=True)
    library_lines = [line.strip() for line in dependencies.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(library_lines) != 1 or Path(library_lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("dynamic loader does not resolve the expected GROMACS library")
    inputs = [PROTOCOL, TRACE, Path(__file__).resolve(), Path(precision.__file__).resolve(),
              Path(previous.__file__).resolve(), HERE / "validate_whole_molecule_gromacs.py",
              previous.FIXTURE, previous.ENVIRONMENT]
    input_hashes = {str(path.relative_to(HERE)): precision.sha256(path) for path in inputs}
    libm = ctypes.CDLL("libm.so.6")
    fma = libm.fma
    fma.argtypes = [ctypes.c_double] * 3
    fma.restype = ctypes.c_double
    fixture = json.loads(previous.FIXTURE.read_text())
    case = next(case for case in fixture["cases"] if case["id"] == "star_policy_probe")

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        compiler = subprocess.check_output(["g++", "--version"], text=True).splitlines()[0]
        compile_command = ["g++", "-shared", "-fPIC", "-O2", str(TRACE), "-o", str(base / "fit-trace.so"), "-ldl"]
        subprocess.run(compile_command, check=True, capture_output=True, text=True)
        previous.fixture_inputs(case, fixture, base)
        commands = []

        def run(arguments, stdin="", extra_env=None):
            commands.append(["gmx_d", *arguments])
            result = subprocess.run([str(gmx), *arguments], input=stdin, cwd=base,
                                    env={**env, **(extra_env or {})}, capture_output=True, text=True)
            (base / f"command-{len(commands):03d}.log").write_text(result.stdout + "\n" + result.stderr)
            if result.returncode:
                raise RuntimeError(f"GROMACS failed ({result.returncode}): {arguments}\n{result.stderr}")

        run(["grompp", "-f", "fixture.mdp", "-c", "reference.gro", "-p", "fixture.top", "-o", "fixture.tpr", "-po", "mdout.mdp"])
        run(["trjconv", "-f", "wrapped.gro", "-s", "fixture.tpr", "-o", "whole.gro", "-pbc", "whole"], "0\n")
        run(["trjconv", "-f", "whole.gro", "-s", "fixture.tpr", "-o", "cluster.gro", "-pbc", "cluster"], "0\n0\n")
        cluster = read_gro(base / "cluster.gro", 6, 2)
        if not np.allclose(cluster[1] - cluster[0], (cluster[1] - cluster[0])[0], atol=1e-10, rtol=0):
            raise ValueError("input frames are not rigid translations")
        results = []
        for count in precision.COUNTS:
            trajectory = base / f"n{count}.gro"
            trajectory.write_text("".join(previous.gro_frame(cluster[i % 2], fixture["cell"], i) for i in range(count)))
            base_args = ["rmsf", "-f", trajectory.name, "-s", "fixture.tpr", "-xvg", "none", "-fit"]
            baseline, traced = base / f"n{count}-baseline.xvg", base / f"n{count}-traced.xvg"
            trace = base / f"n{count}-trace.txt"
            sqrt_trace = base / f"n{count}-sqrt.txt"
            sqrt_trace.touch()
            run([*base_args, "-o", baseline.name], "0\n")
            run([*base_args, "-o", traced.name], "0\n", {"LD_PRELOAD": str(base / "fit-trace.so"), "GUMOL_RMSF_FIT_TRACE": str(trace), "GUMOL_RMSF_SQRT_TRACE": str(sqrt_trace)})
            if baseline.read_bytes() != traced.read_bytes():
                raise ValueError("instrumentation changed the RMSF output")
            actual = previous.read_rmsf(baseline, 6, allow_nonfinite=True)
            fitted = read_trace(trace, count, 6)
            computed = moments(fitted, fma)
            actual_nan = np.flatnonzero(~np.isfinite(actual)).tolist()
            predicted_nan = [i for i, item in enumerate(computed) if item["moment_trace_nm2"] < 0]
            sqrt_rows = [line.split() for line in sqrt_trace.read_text().splitlines()]
            if any(len(row) != 2 or int(row[0]) != 0x451c for row in sqrt_rows) or len(sqrt_rows) != len(actual_nan):
                raise ValueError("negative sqrt calls do not match the pinned RMSF output call site")
            actual_variances = [float(row[1]) for row in sqrt_rows]
            exact_match = actual_nan == predicted_nan and all(
                value == computed[atom]["moment_trace_nm2"]
                for atom, value in zip(actual_nan, actual_variances))
            results.append({"frames": count, "trajectory_sha256": precision.sha256(trajectory),
                            "output_sha256": precision.sha256(baseline), "trace_sha256": precision.sha256(trace),
                            "sqrt_trace_sha256": precision.sha256(sqrt_trace),
                            "raw_output_rows": baseline.read_text().splitlines(),
                            "observed_nonfinite_atoms_zero_based": actual_nan,
                            "predicted_nonfinite_atoms_zero_based": predicted_nan,
                            "nonfinite_pattern_matches": actual_nan == predicted_nan,
                            "negative_sqrt_arguments_nm2_in_output_order": actual_variances,
                            "negative_sqrt_arguments_match_reconstruction_exactly": exact_match,
                            "atoms": computed})
        artifacts = {name: precision.sha256(base / name) for name in
                     ("fit-trace.so", "fixture.tpr", "wrapped.gro", "reference.gro", "fixture.top", "fixture.mdp", "whole.gro", "cluster.gro")}
        logs = {p.name: precision.sha256(p) for p in sorted(base.glob("command-*.log"))}
        return results, artifacts, logs, commands, compiler, compile_command

    if args.work_dir:
        retained = str(args.work_dir.resolve())
        results, artifacts, logs, commands, compiler, compile_command = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-rmsf-moments-") as temporary:
            results, artifacts, logs, commands, compiler, compile_command = evaluate(Path(temporary) / "fixture")
    if precision.sha256(executable) != expected or precision.sha256(library) != library_hash or any(precision.sha256(HERE / name) != value for name, value in input_hashes.items()):
        raise ValueError("input or executable changed during evaluation")
    record = {"schema_version": 1, "status": "matched" if all(r["negative_sqrt_arguments_match_reconstruction_exactly"] for r in results) else "partial",
              "purpose": "Follow-up diagnostic of fitted RMSF cancellation; not a study validation",
              "upstream_source": {"url": "https://zenodo.org/records/14732103", "archive_sha256": ARCHIVE_SHA256,
                                  "archive_published_md5": "a7918759f46605ff10d726ab7f3f9b0b", "source_member": SOURCE_MEMBER, "source_sha256": SOURCE_SHA256},
              "source_and_build_caveat": "The official release archive is not proof of the exact conda build source or compiler flags.",
              "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": library_hash,
              "gromacs_launcher_sha256": precision.sha256(gmx), "gromacs_version": version,
              "input_sha256": input_hashes, "artifacts_sha256": artifacts, "command_log_sha256": logs,
              "compiler": compiler, "compile_command": compile_command, "commands": commands,
              "python_version": sys.version.split()[0], "numpy_version": np.__version__,
              "environment": {"OMP_NUM_THREADS": "1"}, "temporary_artifact_directory": retained,
              "dynamic_library_resolved": str(library.resolve()),
              "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/reproduce_gromacs_rmsf_moments.py", "--gmx", "PATH_TO_PINNED_GMX_D", "--source-archive", "PATH_TO_GROMACS_2024_5_TAR_GZ"],
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=HERE, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=HERE, text=True).strip()),
              "runs": results,
              "limitations": "Negative square-root arguments are observed directly at the pinned binary's non-residue RMSF output call site; other internal values are reconstructed. This AVX2/FMA result applies only to the pinned binary and synthetic rigid translations."}
    print(json.dumps(record, indent=2, allow_nan=False))
    if record["status"] != "matched":
        sys.exit(1)


if __name__ == "__main__":
    main()
