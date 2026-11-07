#!/usr/bin/env python3
"""Validate simultaneous component and atom crossings in recorded TRRs."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

import reproduce_gromacs_rmsf_moments as pinned
import validate_multiaxis_wrapped_jumps as multiaxis
import validate_multiselection_offline_trr as reference

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIXTURE = HERE / "fixtures/simultaneous_component_probe.json"
PROTOCOL = HERE / "gates/20261107/assembly-offline-v3/SIMULTANEOUS_COMPONENT_PROTOCOL.md"
MIN_CENTER_MARGIN = 1e-8


def calibrate_partners(adjusted, fixture, steps, frames):
    points = np.asarray(adjusted, dtype=float).copy()
    original = np.asarray(fixture["coordinates"], dtype=float)
    if points.shape != (6, 3) or original.shape != (6, 3) or frames.shape != (20, 6, 3) or not np.isfinite(points).all() or not np.isfinite(original).all() or not np.isfinite(frames).all() or not np.array_equal(steps, np.arange(1, 21)):
        raise ValueError("invalid partner calibration frames")
    before, after = fixture["target_before_step"], fixture["target_after_step"]
    if (before, after) != (10, 11):
        raise ValueError("unexpected target interval")
    observations = []
    for target in fixture["targets"]:
        component, axis = target["component"], target["axis"]
        partner = component * 2 + 1
        first, second = float(frames[before - 1, partner, axis]), float(frames[after - 1, partner, axis])
        if abs(first - second) < 1e-5:
            raise ValueError("partner calibration motion is insufficiently resolved")
        shift = 15.0 - 0.5 * (first + second)
        if not np.isfinite(shift) or shift == 0 or abs(shift) > fixture["max_calibration_shift_angstrom"]:
            raise ValueError("partner calibration shift is outside the declared bounds")
        points[partner, axis] = original[partner, axis] + shift
        observations.append({"component": component, "atom": partner, "axis": axis,
                             "calibration_before_angstrom": first, "calibration_after_angstrom": second,
                             "atom_shift_angstrom": shift})
    return points, observations


def check_components(default_frames, wrapped_frames, steps, fixture):
    base = multiaxis.compare_jumps(default_frames, wrapped_frames, steps, fixture)
    whole = np.asarray([reference.reconstruct(frame, np.asarray([30.0] * 3)) for frame in default_frames])
    masses = np.asarray(reference.MASSES)
    outcomes = []
    for target in fixture["targets"]:
        component, axis = target["component"], target["axis"]
        atoms = [2 * component, 2 * component + 1]
        center = np.average(whole[:, atoms, axis], axis=1, weights=masses[atoms])
        first, second = float(center[9]), float(center[10])
        margin = min(abs(first - 15.0), abs(second - 15.0))
        center_crosses = (first - 15.0) * (second - 15.0) < 0 and margin >= MIN_CENTER_MARGIN
        atom_results = []
        for atom in atoms:
            events = [event for event in base["all_detected_image_jumps"] if event["atom"] == atom and event["axis"] == axis]
            passed = len(events) == 1 and events[0]["before_step"] == 10 and events[0]["after_step"] == 11
            atom_results.append({"atom": atom, "status": "passed" if passed else "partial", "events": events})
        passed = bool(center_crosses) and all(item["status"] == "passed" for item in atom_results)
        outcomes.append({**target, "status": "passed" if passed else "partial", "atoms": atom_results,
                         "center_before_angstrom": first, "center_after_angstrom": second,
                         "center_boundary_margin_angstrom": margin, "center_crossed": bool(center_crosses)})
    return {"status": "passed" if all(item["status"] == "passed" for item in outcomes) else "partial",
            "components": outcomes, "detected_image_jumps": base["all_detected_image_jumps"],
            "maximum_wrapped_coordinate_error_angstrom": base["maximum_wrapped_coordinate_error_angstrom"],
            "maximum_reconstructed_root_relative_error_angstrom": base["maximum_reconstructed_root_relative_error_angstrom"]}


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
    gumol_hash, launcher_hash = multiaxis.sha(gumol), multiaxis.sha(gmx)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    executable = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(reference.earlier.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = executable.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if multiaxis.sha(executable) != expected or executable.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or multiaxis.sha(library) != pinned.LIBRARY_SHA256:
        raise ValueError("GROMACS differs from pinned build")
    deps = subprocess.check_output(["ldd", str(executable)], env=env, text=True)
    lines = [line.strip() for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(lines) != 1 or Path(lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("GROMACS dynamic library resolution differs")
    fixture = json.loads(FIXTURE.read_text())
    if fixture["targets"] != [{"component": 0, "representative": 0, "axis": 0}, {"component": 1, "representative": 2, "axis": 1}, {"component": 2, "representative": 4, "axis": 2}] or fixture["max_calibration_shift_angstrom"] != 0.02:
        raise ValueError("fixture differs from declared diagnostic domain")
    sources = [PROTOCOL, FIXTURE, Path(__file__).resolve(), Path(multiaxis.__file__).resolve(), Path(reference.__file__).resolve(),
               Path(reference.precision.__file__).resolve(), Path(reference.pinned.__file__).resolve(), Path(reference.earlier.__file__).resolve(), reference.earlier.ENVIRONMENT,
               ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "src/run_record.rs", ROOT / "src/run_record/diagnostic.rs", ROOT / "src/run_record/diagnostic/offline.rs", ROOT / "src/run_record/diagnostic/offline_assembly.rs",
               ROOT / "gumol-input/src/verified_amber.rs", ROOT / "gumol-core/src/sys/config/cells.rs", ROOT / "gumol-core/src/sys/chfl.rs", ROOT / "gumol-sim/src/analysis/mod.rs", ROOT / "gumol-sim/src/analysis/assembly.rs", ROOT / "gumol-sim/src/analysis/reconstruct.rs", ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "gumol-sim/src/analysis/geometry.rs", ROOT / "gumol-sim/src/output/analysis.rs"]
    source_hashes = {str(path.relative_to(ROOT)): multiaxis.sha(path) for path in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        preliminary, calibration = multiaxis.calibration_run(gumol, gmx, base / "calibration", fixture, env)
        steps, _, frames = reference.read_g96(base / "calibration/decoded.g96")
        adjusted, partner_shifts = calibrate_partners(preliminary, fixture, steps, frames)
        validation = multiaxis.validation_run(gumol, gmx, base / "validation", adjusted, fixture, env)
        default_steps, _, default_frames = reference.read_g96(base / "validation/default.g96")
        wrapped_steps, _, wrapped_frames = reference.read_g96(base / "validation/wrapped.g96")
        if not np.array_equal(default_steps, wrapped_steps):
            raise ValueError("validation trajectory schedules differ")
        components = check_components(default_frames, wrapped_frames, default_steps, fixture)
        calibration_base = base / "calibration"
        if (multiaxis.sha(calibration_base / "attempt/record.json") != calibration["source_record_sha256"]
            or multiaxis.sha(calibration_base / "attempt/capture.json") != calibration["capture_sha256"]
            or multiaxis.sha(calibration_base / "attempt/outputs/segment.trr") != calibration["trajectory_sha256"]
            or multiaxis.sha(calibration_base / "decoded.g96") != calibration["decoded_g96_sha256"]
            or any(multiaxis.sha(calibration_base / name) != digest for name, digest in calibration["input_sha256"].items())):
            raise ValueError("calibration artifacts changed during validation")
        for name in ("default", "wrapped"):
            if multiaxis.sha(base / f"validation/{name}.g96") != validation["captures"][name]["decoded_g96_sha256"]:
                raise ValueError("decoded validation trajectory changed")
        return adjusted, calibration, partner_shifts, validation, components

    if args.work_dir:
        retained = str(args.work_dir.resolve())
        adjusted, calibration, partner_shifts, validation, components = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-simultaneous-components-") as temporary:
            adjusted, calibration, partner_shifts, validation, components = evaluate(Path(temporary) / "fixture")
    if multiaxis.sha(gumol) != gumol_hash or multiaxis.sha(gmx) != launcher_hash or multiaxis.sha(executable) != expected or multiaxis.sha(library) != pinned.LIBRARY_SHA256 or any(multiaxis.sha(ROOT / name) != digest for name, digest in source_hashes.items()):
        raise ValueError("source or executable changed during evaluation")
    status = "passed" if validation["image_jump"]["status"] == components["status"] == "passed" else "partial"
    result = {"schema_version": 1, "status": status, "purpose": "simultaneous recorded component-center and atom crossings",
              "input_sha256": source_hashes, "gumol_executable_sha256": gumol_hash, "gromacs_launcher_sha256": launcher_hash,
              "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": pinned.LIBRARY_SHA256, "gromacs_version": version,
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "python_version": sys.version.split()[0], "numpy_version": np.__version__, "execution_environment": reference.THREADS,
              "limits": {"observable_absolute_angstrom": reference.LIMIT, "time_absolute_ps": reference.TIME_LIMIT, "minimum_center_boundary_margin_angstrom": MIN_CENTER_MARGIN},
              "temporary_artifact_directory": retained, "adjusted_input_coordinates_angstrom": adjusted.tolist(),
              "calibration": calibration, "partner_calibration_shifts": partner_shifts, "validation": validation, "component_crossings": components,
              "calibration_method": "Representative midpoint shifts were initially applied to both component atoms; each partner was then set from its own midpoint shift, without another simulation or iterative tuning.",
              "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_simultaneous_components.py", "--gumol", "target/release/gumol", "--gmx", "PATH_TO_PINNED_GMX_D"],
              "limitations": "Post-observation calibrated synthetic fixture; local pins are not authentication. GROMACS decodes the recorded trajectory but is not an independent simulation. No no-jump or study-model validation."}
    print(json.dumps(result, indent=2, allow_nan=False))
    if status != "passed":
        sys.exit(1)


if __name__ == "__main__":
    main()
