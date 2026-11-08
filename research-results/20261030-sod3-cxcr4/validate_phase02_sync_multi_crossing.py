#!/usr/bin/env python3
"""Compare synchronized interacting dimers crossing periodic boundaries."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np

import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase
import validate_phase02_scaled_force_pressure as force_pressure
import validate_phase02_sync_barostat as short

ROOT, GATE = bonded.ROOT, bonded.GATE
PROTOCOL = GATE / "SYNC_MULTI_CROSSING_EVERYSTEP_PROTOCOL.md"
GRO = GATE / "sync-multi-crossing.gro"
TOP = GATE / "sync-multi-crossing.top"
GENERATOR = ROOT / "research-results/20261030-sod3-cxcr4/generate_phase02_sync_multi_crossing.py"
STEPS = list(range(101))


def first_crossing(positions, boxes, atom, axis, steps):
    fractions = np.mod(positions[:, atom, axis] / boxes[:, axis], 1.0)
    differences = np.diff(fractions)
    if np.any(np.abs(np.abs(differences) - 0.5) < 1e-10):
        raise ValueError("ambiguous half-cell crossing")
    differences -= np.rint(differences)
    if np.any(np.abs(differences) >= 0.1):
        raise ValueError("fractional displacement is too large to follow at this cadence")
    unwrapped = np.concatenate(([fractions[0]], fractions[0] + np.cumsum(differences)))
    initial = math.floor(unwrapped[0])
    return next((int(steps[i]) for i, value in enumerate(unwrapped) if math.floor(value) != initial), None)


def compare(gumol, reference, dt):
    if not isinstance(gumol, dict) or set(gumol) != {"schema_version", "dt_fs", "frames"} or gumol["schema_version"] != 1 or gumol["dt_fs"] != dt * 1000 or not isinstance(gumol["frames"], list) or len(gumol["frames"]) != 101:
        raise ValueError("invalid Gumol identity")
    shapes = {"position": (101, 13), "velocity": (101, 13), "force": (101, 13), "box": (101, 7), "pressure": (101, 10)}
    refs = {}
    for name, shape in shapes.items():
        value = np.asarray(reference.get(name), dtype=float)
        if value.shape != shape or not np.isfinite(value).all() or np.max(np.abs(value[:, 0] - np.array(STEPS) * dt)) > 1e-9:
            raise ValueError(f"invalid reference {name}")
        refs[name] = value
    if np.any(refs["box"][:, 1:4] <= 0) or np.max(np.abs(refs["box"][:, 4:])) > 1e-12:
        raise ValueError("invalid reference cell")
    checks = []
    def add(step, name, actual, expected, limit):
        if not math.isfinite(actual) or not math.isfinite(expected):
            raise ValueError("non-finite comparison")
        error = abs(actual - expected)
        checks.append({"step": step, "quantity": name, "actual": actual, "reference": expected, "error": error, "limit": limit, "passed": error <= limit})
    fixture_rows = [line[20:].split() for line in GRO.read_text().splitlines()[2:6]]
    if len(fixture_rows) != 4 or any(len(row) != 6 for row in fixture_rows):
        raise ValueError("invalid fixture")
    fixture_positions = np.asarray([[float(v) for v in row[:3]] for row in fixture_rows])
    if not np.isfinite(fixture_positions).all():
        raise ValueError("non-finite fixture")
    fixture_delta = refs["position"][0, 1:].reshape(4, 3) - fixture_positions
    fixture_delta -= refs["box"][0, 1:4] * np.rint(fixture_delta / refs["box"][0, 1:4])
    for index, delta in enumerate(fixture_delta.ravel()):
        add(0, f"reference_fixture_position_nm[{index}]", float(delta), 0.0, 1e-9)
    for i in range(3):
        add(0, f"reference_fixture_box_nm[{i}]", float(refs["box"][0, i + 1]), 3.0, 1e-12)
    all_frames = []
    for step, frame in enumerate(gumol["frames"]):
        keys = {"step", "time_ps", "positions_nm", "velocities_nm_ps", "forces_kj_mol_nm", "box_nm", "pressure_bar", "position_virial_kj_mol", "applied_scale"}
        if not isinstance(frame, dict) or set(frame) != keys or frame["step"] != step or not math.isfinite(frame["time_ps"]) or abs(frame["time_ps"] - step * dt) > 1e-9:
            raise ValueError("invalid Gumol frame")
        values = {}
        for key, shape in (("positions_nm", (4, 3)), ("velocities_nm_ps", (4, 3)), ("forces_kj_mol_nm", (4, 3)),
                           ("box_nm", (3,)), ("pressure_bar", (3, 3)), ("position_virial_kj_mol", (3, 3)), ("applied_scale", (3, 3))):
            value = np.asarray(frame[key], dtype=float)
            if value.shape != shape or not np.isfinite(value).all():
                raise ValueError(f"invalid Gumol {key}")
            values[key] = value
        if np.any(values["box_nm"] <= 0) or np.any(np.diag(values["applied_scale"]) <= 0) or np.max(np.abs(values["applied_scale"] - np.diag(np.diag(values["applied_scale"])))) > 1e-12:
            raise ValueError("invalid Gumol cell or scale")
        all_frames.append(values)
    for step in range(100):
        for axis in range(3):
            scale = all_frames[step]["applied_scale"][axis, axis]
            actual = all_frames[step + 1]["box_nm"][axis] / all_frames[step]["box_nm"][axis]
            add(step, f"gumol_recorded_scale[{axis}]", float(scale), float(actual), 1e-12)
    for row, step in enumerate(STEPS):
        frame = gumol["frames"][step]
        keys = {"step", "time_ps", "positions_nm", "velocities_nm_ps", "forces_kj_mol_nm", "box_nm", "pressure_bar", "position_virial_kj_mol", "applied_scale"}
        if not isinstance(frame, dict) or set(frame) != keys or frame["step"] != step or not math.isfinite(frame["time_ps"]) or abs(frame["time_ps"] - step * dt) > 1e-9:
            raise ValueError("invalid Gumol frame")
        arrays = {}
        for key, shape in (("positions_nm", (4, 3)), ("velocities_nm_ps", (4, 3)), ("forces_kj_mol_nm", (4, 3)),
                           ("box_nm", (3,)), ("pressure_bar", (3, 3)), ("position_virial_kj_mol", (3, 3)), ("applied_scale", (3, 3))):
            a = np.asarray(frame[key], dtype=float)
            if a.shape != shape or not np.isfinite(a).all():
                raise ValueError(f"invalid Gumol {key}")
            arrays[key] = a
        if np.any(arrays["box_nm"] <= 0) or np.any(np.diag(arrays["applied_scale"]) <= 0) or np.max(np.abs(arrays["applied_scale"] - np.diag(np.diag(arrays["applied_scale"])))) > 1e-12:
            raise ValueError("invalid Gumol cell or scale")
        for key, ref_key, limit in (("positions_nm", "position", 1e-6), ("velocities_nm_ps", "velocity", 1e-4),
                                     ("forces_kj_mol_nm", "force", 1e-5), ("box_nm", "box", 1e-6), ("pressure_bar", "pressure", .005)):
            actual = arrays[key].ravel()
            expected = refs[ref_key][row, 1:1+len(actual)]
            if key == "positions_nm":
                displacement = actual.reshape(4, 3) - expected.reshape(4, 3)
                box = refs["box"][row, 1:4]
                displacement -= box * np.rint(displacement / box)
                actual = displacement.ravel()
                expected = np.zeros(12)
            for index, (a, b) in enumerate(zip(actual, expected)):
                add(step, f"{key}[{index}]", float(a), float(b), limit)
    first = gumol["frames"][0]
    sensitivity = {"initial_max_force_kj_mol_nm": float(np.max(np.abs(first["forces_kj_mol_nm"]))),
                   "initial_max_velocity_nm_ps": float(np.max(np.abs(first["velocities_nm_ps"]))),
                   "max_scale_difference": float(max(np.max(np.abs(np.diag(f["applied_scale"]) - 1)) for f in gumol["frames"])),
                   "max_position_virial_kj_mol": float(max(np.max(np.abs(f["position_virial_kj_mol"])) for f in gumol["frames"]))}
    if sensitivity["initial_max_force_kj_mol_nm"] <= 1e-5 or sensitivity["initial_max_velocity_nm_ps"] <= 1e-5 or sensitivity["max_scale_difference"] <= 1e-6 or sensitivity["max_position_virial_kj_mol"] <= 1e-8:
        raise ValueError("insensitive fixture")
    gumol_positions = np.asarray([f["positions_nm"] for f in all_frames])
    gumol_boxes = np.asarray([f["box_nm"] for f in all_frames])
    reference_positions = refs["position"][:, 1:].reshape(101, 4, 3)
    reference_boxes = refs["box"][:, 1:4]
    reference_velocities = refs["velocity"][:, 1:].reshape(101, 4, 3)
    gumol_velocities = np.asarray([f["velocities_nm_ps"] for f in all_frames])
    for label, velocity, box in (("gumol", gumol_velocities, gumol_boxes), ("gromacs", reference_velocities, reference_boxes)):
        max_fraction = float(np.max(np.abs(velocity * dt / box[:, None, :])))
        if not math.isfinite(max_fraction) or max_fraction >= 0.1:
            raise ValueError(f"{label} velocity displacement estimate exceeds cadence bound")
    crossings = {}
    for label, atom, axis in (("C1_x", 0, 0), ("C2_y", 2, 1)):
        gumol_step = first_crossing(gumol_positions, gumol_boxes, atom, axis, range(101))
        ref_step = first_crossing(reference_positions, reference_boxes, atom, axis, STEPS)
        crossings[label] = {"gumol_first_observed_step": gumol_step, "gromacs_first_observed_sample": ref_step}
        add(0, f"crossing_{label}_gumol", float(gumol_step is not None), 1.0, 0.0)
        add(0, f"crossing_{label}_gromacs", float(ref_step is not None), 1.0, 0.0)
    return {"status": "passed" if all(c["passed"] for c in checks) else "failed", "checks": checks, "sensitivity": sensitivity, "crossings": crossings}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", required=True, type=Path)
    parser.add_argument("--gmx", required=True, type=Path)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    env = {k: v for k, v in os.environ.items() if not k.startswith("LD_")}
    env.update(OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_hash, launcher = bonded.sha(gumol), bonded.sha(gmx)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(bonded.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = actual.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if bonded.sha(actual) != expected or actual.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or bonded.sha(library) != bonded.LIBRARY_SHA256:
        raise ValueError("unpinned reference")
    deps = subprocess.check_output(["ldd", str(actual)], env=env, text=True)
    resolved = [line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(resolved) != 1 or Path(resolved[0]).resolve() != library.resolve():
        raise ValueError("unexpected reference library")
    if subprocess.check_output([sys.executable, str(GENERATOR)], text=True) != GRO.read_text():
        raise ValueError("fixture differs from generator")
    files = [Path(__file__).resolve(), Path(bonded.__file__).resolve(), Path(phase.__file__).resolve(), Path(force_pressure.__file__).resolve(), Path(short.__file__).resolve(),
             ROOT / "research-results/20261030-sod3-cxcr4/validate_phase02_scaled_force_impulses.py", PROTOCOL, GATE / "SYNC_MULTI_CROSSING_PROTOCOL.md", GENERATOR, GRO,
             TOP, bonded.ENVIRONMENT, ROOT / "examples/phase2_synchronized_multi_crossing.rs", ROOT / "Cargo.toml", ROOT / "Cargo.lock",
             ROOT / "gumol-core/Cargo.toml", ROOT / "gumol-sim/Cargo.toml", ROOT / "gumol-input/Cargo.toml"]
    files += sorted((ROOT / "gumol-core/src").rglob("*.rs")) + sorted((ROOT / "gumol-sim/src").rglob("*.rs")) + sorted((ROOT / "gumol-input/src").rglob("*.rs"))
    pins = {str(p.relative_to(ROOT)): bonded.sha(p) for p in files}
    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        commands, cases = [], []
        def run(command, data=None):
            command = [str(x) for x in command]
            commands.append(command)
            p = subprocess.run(command, cwd=base, env=env, input=data, text=True, capture_output=True, timeout=120, errors="replace")
            (base / f"command-{len(commands):03}.log").write_text(p.stdout + "\n" + p.stderr)
            if p.returncode:
                raise RuntimeError(f"failed {command}: {p.stderr[-4000:]}")
            return p
        for dt in (1., 2.):
            name = f"{int(dt)}fs"
            mdp = phase.mdp(dt, "on")
            replacements = (("nsteps = 1", "nsteps = 100"), ("tau-p = 1.25", "tau-p = 1.3"), ("compressibility = 0.005 0.005", "compressibility = 0.003 0.003"),
                            ("ref-p = 150 75", "ref-p = 110 90"))
            for before, after in replacements:
                if mdp.count(before) != 1:
                    raise ValueError("unexpected base settings")
                mdp = mdp.replace(before, after)
            (base / f"{name}.mdp").write_text(mdp)
            gumol_data = json.loads(run([gumol, GRO, str(dt)]).stdout)
            pre = run([gmx, "grompp", "-f", f"{name}.mdp", "-c", GRO, "-p", TOP, "-o", f"{name}.tpr", "-po", f"{name}-processed.mdp", "-maxwarn", "2"])
            if len(re.findall(r"WARNING \d+ \[", pre.stderr)) != 2 or "The Berendsen barostat does not generate any strictly correct ensemble" not in pre.stderr or "You are not using center of mass motion removal" not in pre.stderr:
                raise ValueError("unexpected preprocessing warning")
            run([gmx, "mdrun", "-s", f"{name}.tpr", "-deffnm", name, "-nt", "1", "-nb", "cpu"])
            log = (base / f"{name}.log").read_text()
            if "Using the modular simulator." not in log or not re.search(r"(?im)^\s*lincs\s+\d", log):
                raise ValueError("reference path differs")
            run([gmx, "traj", "-s", f"{name}.tpr", "-f", f"{name}.trr", "-ox", f"{name}-position.xvg", "-ov", f"{name}-velocity.xvg", "-of", f"{name}-force.xvg", "-ob", f"{name}-box.xvg", "-xvg", "none", "-fp"], "0\n")
            names = [f"Pres-{i}{j}" for i in "XYZ" for j in "XYZ"]
            run([gmx, "energy", "-f", f"{name}.edr", "-o", f"{name}-pressure.xvg", "-xvg", "xmgrace", "-dp"], "\n".join(names) + "\n0\n")
            text = (base / f"{name}-pressure.xvg").read_text()
            legends = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', text, re.MULTILINE)
            if legends != [(str(i), n) for i, n in enumerate(names)] or '@    yaxis  label "(bar)"' not in text:
                raise ValueError("unexpected pressure labels or units")
            ref = {kind: phase.rows(base / f"{name}-{kind}.xvg", 101, cols) for kind, cols in (("position", 13), ("velocity", 13), ("force", 13), ("box", 7), ("pressure", 10))}
            cases.append({"dt_fs": dt, "gumol": gumol_data, "gromacs": ref, "comparison": compare(gumol_data, ref, dt / 1000)})
        return {"status": "passed" if all(c["comparison"]["status"] == "passed" for c in cases) else "failed", "cases": cases,
                "commands": commands, "artifact_sha256": {p.name: bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()}}
    if args.work_dir:
        retained = str(args.work_dir.resolve())
        result = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-sync-long-water-") as d:
            result = evaluate(Path(d) / "run")
    if bonded.sha(gumol) != gumol_hash or bonded.sha(gmx) != launcher or bonded.sha(actual) != expected or bonded.sha(library) != bonded.LIBRARY_SHA256 or any(bonded.sha(ROOT / p) != h for p, h in pins.items()):
        raise ValueError("input or executable changed during comparison")
    report = {"schema_version": 1, "status": result["status"], "input_sha256": pins, "gumol_binary_sha256": gumol_hash,
              "gromacs_launcher_sha256": launcher, "gromacs_actual_binary_sha256": expected,
              "gromacs_library_sha256": bonded.LIBRARY_SHA256, "gromacs_version": version, "numpy_version": np.__version__,
              "environment": {"OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"}, "temporary_artifact_directory": retained,
              "result": result, "limitations": "Two interacting 100-step boundary-crossing dimers; no thermostat, membrane, study model or production validation."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
