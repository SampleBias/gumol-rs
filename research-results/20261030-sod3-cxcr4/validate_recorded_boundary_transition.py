#!/usr/bin/env python3
"""Verify a real between-frame cell-plane crossing in controlled recorded runs."""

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
import validate_multiselection_offline_trr as previous

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROTOCOL = HERE / "gates/20261107/assembly-offline-v3/BOUNDARY_TRANSITION_PROTOCOL.md"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def crossing(values, steps, boundary=15.0):
    values = np.asarray(values, dtype=float)
    steps = np.asarray(steps)
    if values.shape != (previous.FRAMES,) or steps.shape != values.shape or not np.isfinite(values).all() or not np.array_equal(steps, np.arange(1, previous.FRAMES + 1)):
        raise ValueError("invalid crossing series")
    candidates = np.flatnonzero((values[:-1] > boundary) & (values[1:] < boundary))
    if len(candidates) != 1 or values[0] <= boundary + 2e-6 or values[-1] >= boundary - 2e-6:
        raise ValueError("expected a resolved positive-to-negative boundary transition")
    i = int(candidates[0])
    return {"before_step": int(steps[i]), "after_step": int(steps[i + 1]),
            "before_x_angstrom": float(values[i]), "after_x_angstrom": float(values[i + 1]),
            "centered_cell_index_before": int(np.floor((values[i] + boundary) / (2 * boundary))),
            "centered_cell_index_after": int(np.floor((values[i + 1] + boundary) / (2 * boundary)))}


def evaluate_crossing(frames, steps):
    lengths = np.asarray([30.0] * 3)
    if frames.shape != (previous.FRAMES, 6, 3) or not np.isfinite(frames).all():
        raise ValueError("invalid recorded frames")
    whole = np.asarray([previous.reconstruct(frame, lengths) for frame in frames])
    masses = np.asarray(previous.MASSES)
    com = np.average(whole[:, 4:6, :], axis=1, weights=masses[4:6])
    try:
        component = crossing(com[:, 0], steps)
    except ValueError:
        component = None
    try:
        representative = crossing(frames[:, 4, 0], steps)
    except ValueError:
        representative = None
    if (component is not None and (component["centered_cell_index_before"] != 1 or component["centered_cell_index_after"] != 0)) or (representative is not None and (representative["centered_cell_index_before"] != 1 or representative["centered_cell_index_after"] != 0)):
        raise ValueError("centered-cell image indices did not change")
    wrapped = (frames + 15.0) % lengths - 15.0
    wrapped_whole = np.asarray([previous.reconstruct(frame, lengths) for frame in wrapped])
    relative = whole - whole[:, :1, :]
    wrapped_relative = wrapped_whole - wrapped_whole[:, :1, :]
    error = float(np.max(np.abs(relative - wrapped_relative)))
    if error > 1e-10:
        raise ValueError("independent reimaged-coordinate control differs")
    max_raw_step = float(np.max(np.abs(np.diff(frames, axis=0))))
    if max_raw_step >= 1.0:
        raise ValueError("recorded coordinates contain an unexpected large jump")
    return {"crossing_requirements_met": component is not None and representative is not None,
            "component_center_of_mass": component, "representative_atom_4": representative,
            "component_first_x_angstrom": float(com[0, 0]),
            "component_last_x_angstrom": float(com[-1, 0]),
            "representative_first_x_angstrom": float(frames[0, 4, 0]),
            "representative_last_x_angstrom": float(frames[-1, 4, 0]),
            "maximum_absolute_raw_coordinate_step_angstrom": max_raw_step,
            "independent_reimaged_control_max_root_relative_error_angstrom": error,
            "recorded_coordinate_convention": "continuous unwrapped positions; no source-TRR image jump is claimed"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new directory for retained artifacts")
    args = parser.parse_args()
    env = {**os.environ, **previous.THREADS}
    for key in ("LD_PRELOAD", "LD_LIBRARY_PATH", "LD_AUDIT", "LD_DEBUG"):
        env.pop(key, None)
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_hash, launcher_hash = sha(gumol), sha(gmx)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(previous.earlier.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = actual.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if sha(actual) != expected or actual.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or sha(library) != pinned.LIBRARY_SHA256:
        raise ValueError("GROMACS differs from the pinned build")
    deps = subprocess.check_output(["ldd", str(actual)], env=env, text=True)
    lines = [line.strip() for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(lines) != 1 or Path(lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("GROMACS dynamic library resolution differs")
    sources = [PROTOCOL, Path(__file__).resolve(), Path(previous.__file__).resolve(), Path(previous.precision.__file__).resolve(),
               Path(previous.pinned.__file__).resolve(), Path(previous.earlier.__file__).resolve(), previous.earlier.ENVIRONMENT,
               ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "src/run_record/diagnostic.rs", ROOT / "src/run_record/diagnostic/offline.rs",
               ROOT / "src/run_record/diagnostic/offline_assembly.rs", ROOT / "gumol-sim/src/analysis/mod.rs", ROOT / "gumol-sim/src/analysis/assembly.rs",
               ROOT / "gumol-sim/src/analysis/reconstruct.rs", ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "gumol-sim/src/analysis/geometry.rs",
               ROOT / "gumol-sim/src/output/analysis.rs", ROOT / "gumol-core/src/sys/chfl.rs"]
    hashes = {str(path.relative_to(ROOT)): sha(path) for path in sources}
    original_make = previous.make_inputs

    offset = 0.0005

    def crossing_inputs(directory, temperature):
        original_make(directory, temperature)
        path = directory / "fixture.inpcrd"
        original = path.read_text()
        old = "14.8 -1.1 0.6  -14.7 -1.2 1.2"
        new = f"{15.0 + offset:.4f} -1.1 0.6  {-15.0 + offset:.4f} -1.2 1.2"
        if original.count(old) != 1:
            raise ValueError("unexpected original coordinate fixture")
        path.write_text(original.replace(old, new))

    previous.make_inputs = crossing_inputs

    def evaluate(base):
        nonlocal offset
        base.mkdir(parents=True, exist_ok=False)
        conditions = []
        for offset, label in ((0.0005, "original"), (0.0001, "post-observation")):
            for temp in previous.TEMPERATURES:
                directory = base / f"{label}-{temp}K"
                outcome = previous.run_condition(gumol, gmx, directory, temp, env)
                steps, _, frames = previous.read_g96(directory / "decoded.g96")
                outcome["crossing"] = evaluate_crossing(frames, steps)
                outcome["observable_comparison_status"] = outcome["status"]
                outcome["status"] = "passed" if outcome["crossing"]["crossing_requirements_met"] else "partial"
                outcome["starting_offset_angstrom"] = offset
                outcome["fixture_phase"] = label
                conditions.append(outcome)
        return conditions

    if args.work_dir:
        retained = str(args.work_dir.resolve())
        conditions = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-boundary-transition-") as temporary:
            conditions = evaluate(Path(temporary) / "fixture")
    if sha(gumol) != gumol_hash or sha(gmx) != launcher_hash or sha(actual) != expected or sha(library) != pinned.LIBRARY_SHA256 or any(sha(ROOT / name) != digest for name, digest in hashes.items()):
        raise ValueError("source or executable changed during comparison")
    crossings_observed = all(any(c["temperature_kelvin"] == temp and c["crossing"]["crossing_requirements_met"] for c in conditions) for temp in previous.TEMPERATURES)
    results = {"schema_version": 1, "status": "passed" if all(c["status"] == "passed" for c in conditions) else "partial", "crossings_observed_at_both_temperatures": crossings_observed,
               "original_protocol_prefix_sha256": hashlib.sha256(PROTOCOL.read_bytes().split(b"\n## Post-observation closer-start control\n", 1)[0]).hexdigest(),
               "summary": {"conditions": len(conditions), "conditions_satisfying_both_crossing_requirements": sum(c["status"] == "passed" for c in conditions),
                           "maximum_absolute_difference_angstrom": {kind: max(c["selections"][name]["maximum_absolute_difference_angstrom"][kind] for c in conditions for name in previous.SELECTIONS) for kind in ("rg", "rmsd", "rmsf")}},
               "original_protocol_status": "passed" if all(c["crossing"]["crossing_requirements_met"] for c in conditions if c["fixture_phase"] == "original") else "partial",
               "post_observation_control_status": "passed" if all(c["crossing"]["crossing_requirements_met"] for c in conditions if c["fixture_phase"] == "post-observation") else "partial", "purpose": "recorded component crossing of centered periodic cell boundary",
               "input_sha256": hashes, "gumol_executable_sha256": gumol_hash, "gromacs_launcher_sha256": launcher_hash,
               "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": pinned.LIBRARY_SHA256, "gromacs_version": version,
               "python_version": sys.version.split()[0], "numpy_version": np.__version__, "execution_environment": previous.THREADS,
               "rustc_version": subprocess.check_output(["rustc", "--version"], text=True).strip(), "cargo_version": subprocess.check_output(["cargo", "--version"], text=True).strip(),
               "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
               "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
               "observable_limit_angstrom": previous.LIMIT, "time_limit_ps": previous.TIME_LIMIT,
               "temporary_artifact_directory": retained, "conditions": conditions,
               "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_recorded_boundary_transition.py", "--gumol", "target/release/gumol", "--gmx", "PATH_TO_PINNED_GMX_D"],
               "limitations": "Continuous unwrapped recorded trajectories, not a recorded coordinate image jump; independent reimaging is a derived reference-only control. Synthetic diagnostic, not no-jump or study validation. Digest pins are locally calculated."}
    print(json.dumps(results, indent=2, allow_nan=False))
    if results["status"] != "passed":
        sys.exit(1)


if __name__ == "__main__":
    main()
