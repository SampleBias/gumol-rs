#!/usr/bin/env python3
"""Post-hoc compare reference-bounded thermostat and barostat trajectories."""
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
PROTOCOL = GATE / "SYNC_THERMOSTAT_BOUND_PROTOCOL.md"
CONTROL = GATE / "sync-long-water-reference.json"
STEPS = list(range(0, 101, 10))


def compare(gumol, reference, dt):
    if not isinstance(gumol, dict) or set(gumol) != {"schema_version", "dt_fs", "frames"} or gumol["schema_version"] != 1 or gumol["dt_fs"] != dt * 1000 or not isinstance(gumol["frames"], list) or len(gumol["frames"]) != 101:
        raise ValueError("invalid Gumol identity")
    shapes = {"position": (11, 13), "velocity": (11, 13), "force": (11, 13), "box": (11, 7), "pressure": (11, 10)}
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
    fixture_rows = [line[20:].split() for line in short.GRO.read_text().splitlines()[2:6]]
    if len(fixture_rows) != 4 or any(len(row) != 6 for row in fixture_rows):
        raise ValueError("invalid fixture")
    fixture_positions = np.asarray([[float(v) for v in row[:3]] for row in fixture_rows])
    if not np.isfinite(fixture_positions).all():
        raise ValueError("non-finite fixture")
    for index, (actual, expected) in enumerate(zip(refs["position"][0, 1:], fixture_positions.ravel())):
        add(0, f"reference_fixture_position_nm[{index}]", float(actual), float(expected), 1e-9)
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
            for index, (a, b) in enumerate(zip(actual, expected)):
                add(step, f"{key}[{index}]", float(a), float(b), limit)
    first = gumol["frames"][0]
    sensitivity = {"initial_max_force_kj_mol_nm": float(np.max(np.abs(first["forces_kj_mol_nm"]))),
                   "initial_max_velocity_nm_ps": float(np.max(np.abs(first["velocities_nm_ps"]))),
                   "max_scale_difference": float(max(np.max(np.abs(np.diag(f["applied_scale"]) - 1)) for f in gumol["frames"])),
                   "max_position_virial_kj_mol": float(max(np.max(np.abs(f["position_virial_kj_mol"])) for f in gumol["frames"]))}
    if sensitivity["initial_max_force_kj_mol_nm"] <= 1e-5 or sensitivity["initial_max_velocity_nm_ps"] <= 1e-5 or sensitivity["max_scale_difference"] <= 1e-6 or sensitivity["max_position_virial_kj_mol"] <= 1e-8:
        raise ValueError("insensitive fixture")
    return {"status": "passed" if all(c["passed"] for c in checks) else "failed", "checks": checks, "sensitivity": sensitivity}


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
    if subprocess.check_output([sys.executable, str(short.GENERATOR)], text=True) != short.GRO.read_text():
        raise ValueError("fixture differs from generator")
    files = [Path(__file__).resolve(), Path(bonded.__file__).resolve(), Path(phase.__file__).resolve(), Path(force_pressure.__file__).resolve(), Path(short.__file__).resolve(),
             ROOT / "research-results/20261030-sod3-cxcr4/validate_phase02_scaled_force_impulses.py", PROTOCOL, GATE / "SYNC_THERMOSTAT_WARNING_PROTOCOL.md", GATE / "SYNC_THERMOSTAT_PROTOCOL.md", GATE / "SYNC_LONG_WATER_PROTOCOL.md", CONTROL, short.GENERATOR, short.GRO,
             force_pressure.TOP, bonded.ENVIRONMENT, ROOT / "examples/phase2_synchronized_thermostat_bounded.rs", ROOT / "Cargo.toml", ROOT / "Cargo.lock",
             ROOT / "gumol-core/Cargo.toml", ROOT / "gumol-sim/Cargo.toml", ROOT / "gumol-input/Cargo.toml"]
    files += sorted((ROOT / "gumol-core/src").rglob("*.rs")) + sorted((ROOT / "gumol-sim/src").rglob("*.rs")) + sorted((ROOT / "gumol-input/src").rglob("*.rs"))
    pins = {str(p.relative_to(ROOT)): bonded.sha(p) for p in files}
    control = json.loads(CONTROL.read_text())
    if control["status"] != "passed" or [c["dt_fs"] for c in control["result"]["cases"]] != [1., 2.]:
        raise ValueError("invalid thermostat-off control")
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
                            ("ref-p = 150 75", "ref-p = 110 90"), ("nstenergy = 1", "nstenergy = 10"), ("nstlog = 1", "nstlog = 10"),
                            ("nstxout = 1", "nstxout = 10"), ("nstvout = 1", "nstvout = 10"), ("nstfout = 1", "nstfout = 10"),
                            ("tcoupl = no", "tcoupl = Berendsen\ntc-grps = System\ntau-t = 0.5\nref-t = 300\nnsttcouple = 1"))
            for before, after in replacements:
                if mdp.count(before) != 1:
                    raise ValueError("unexpected base settings")
                mdp = mdp.replace(before, after)
            (base / f"{name}.mdp").write_text(mdp)
            gumol_data = json.loads(run([gumol, short.GRO, str(dt)]).stdout)
            pre = run([gmx, "grompp", "-f", f"{name}.mdp", "-c", short.GRO, "-p", force_pressure.TOP, "-o", f"{name}.tpr", "-po", f"{name}-processed.mdp", "-maxwarn", "3"])
            if len(re.findall(r"WARNING \d+ \[", pre.stderr)) != 3 or "The Berendsen thermostat does not generate the correct kinetic energy" not in pre.stderr or "The Berendsen barostat does not generate any strictly correct ensemble" not in pre.stderr or "You are not using center of mass motion removal" not in pre.stderr:
                raise ValueError("unexpected preprocessing warning")
            run([gmx, "mdrun", "-s", f"{name}.tpr", "-deffnm", name, "-nt", "1", "-nb", "cpu"])
            log = (base / f"{name}.log").read_text()
            if "Using the modular simulator." not in log or not re.search(r"(?im)^\s*settle\s+\d", log):
                raise ValueError("reference path differs")
            run([gmx, "traj", "-s", f"{name}.tpr", "-f", f"{name}.trr", "-ox", f"{name}-position.xvg", "-ov", f"{name}-velocity.xvg", "-of", f"{name}-force.xvg", "-ob", f"{name}-box.xvg", "-xvg", "none", "-fp"], "0\n")
            names = [f"Pres-{i}{j}" for i in "XYZ" for j in "XYZ"]
            run([gmx, "energy", "-f", f"{name}.edr", "-o", f"{name}-pressure.xvg", "-xvg", "xmgrace", "-dp"], "\n".join(names) + "\n0\n")
            text = (base / f"{name}-pressure.xvg").read_text()
            legends = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', text, re.MULTILINE)
            if legends != [(str(i), n) for i, n in enumerate(names)] or '@    yaxis  label "(bar)"' not in text:
                raise ValueError("unexpected pressure labels or units")
            ref = {kind: phase.rows(base / f"{name}-{kind}.xvg", 11, cols) for kind, cols in (("position", 13), ("velocity", 13), ("force", 13), ("box", 7), ("pressure", 10))}
            comparison = compare(gumol_data, ref, dt / 1000)
            prior_case = next(c for c in control["result"]["cases"] if c["dt_fs"] == dt)
            prior_velocity = np.asarray(prior_case["gromacs"]["velocity"], dtype=float)
            current_velocity = np.asarray(ref["velocity"], dtype=float)
            if prior_velocity.shape != (11, 13) or not np.isfinite(prior_velocity).all() or np.max(np.abs(prior_velocity[:, 0] - current_velocity[:, 0])) > 1e-9:
                raise ValueError("invalid thermostat-off comparison")
            difference = float(np.max(np.abs(prior_velocity[:, 1:] - current_velocity[:, 1:])))
            if not math.isfinite(difference) or difference <= 1e-5:
                raise ValueError("thermostat-off control is insensitive")
            comparison["thermostat_off_velocity_difference_nm_ps"] = difference
            cases.append({"dt_fs": dt, "gumol": gumol_data, "gromacs": ref, "comparison": comparison})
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
              "result": result, "limitations": "Post-hoc reused force-driven 100-step water with bounded deterministic thermostat; no canonical sampling, membrane, study model or production validation."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
