#!/usr/bin/env python3
"""Prospective fixed-cell impulse-pressure investigation against GROMACS."""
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

ROOT, GATE = bonded.ROOT, bonded.GATE
HERE = Path(__file__).resolve().parent
INPUTS = HERE / "gates/20261105/dispersion"
FIXTURE = INPUTS / "settle-lj-reference.json"
PROTOCOL = GATE / "CONSTRAINT_PRESSURE_SYNC_PROTOCOL.md"
NAMES = [f"Pres-{a}{b}" for a in "XYZ" for b in "XYZ"]


def xvg(path, columns):
    rows = [line for line in path.read_text().splitlines() if line.strip() and not line.lstrip().startswith(("#", "@"))]
    values = np.asarray([[float(x) for x in row.split()] for row in rows], dtype=float)
    if values.shape != (2, columns) or not np.isfinite(values).all():
        raise ValueError(f"invalid endpoint data in {path}")
    return values


def validate_gumol(data, dt):
    if set(data) != {"schema_version", "dt_fs", "initial", "final", "step_average_constraint_virial_kj_mol", "volume_nm3"} or type(data["schema_version"]) is not int or data["schema_version"] != 1 or type(data["dt_fs"]) not in (int, float) or data["dt_fs"] != dt or type(data["volume_nm3"]) not in (int, float) or not math.isclose(data["volume_nm3"], 27.0, rel_tol=0.0, abs_tol=1e-12):
        raise ValueError("invalid Gumol snapshot identity")
    def tensor(value, shape, name):
        values = np.asarray(value, dtype=object)
        if values.shape != shape or any(type(v) not in (int, float) or not math.isfinite(v) for v in values.flat):
            raise ValueError(f"invalid Gumol {name}")
    for label in ("initial", "final"):
        snapshot = data[label]
        if set(snapshot) != {"positions_nm", "velocities_nm_ps", "forces_kj_mol_nm", "uncorrected_stress_bar"}:
            raise ValueError("invalid Gumol snapshot fields")
        for name, shape in [("positions_nm", (4, 3)), ("velocities_nm_ps", (4, 3)), ("forces_kj_mol_nm", (4, 3)), ("uncorrected_stress_bar", (3, 3))]:
            tensor(snapshot[name], shape, name)
    tensor(data["step_average_constraint_virial_kj_mol"], (3, 3), "impulse tensor")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    env = {k: v for k, v in os.environ.items() if not k.startswith("LD_")}
    env.update(OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_hash, launcher_hash = bonded.sha(gumol), bonded.sha(gmx)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(bonded.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = actual.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if bonded.sha(actual) != expected or actual.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or bonded.sha(library) != bonded.LIBRARY_SHA256:
        raise ValueError("reference executable or library not pinned")
    deps = subprocess.check_output(["ldd", str(actual)], env=env, text=True)
    lines = [line.strip() for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(lines) != 1 or Path(lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("unexpected GROMACS library resolution")
    sources = [Path(__file__).resolve(), Path(bonded.__file__).resolve(), PROTOCOL, FIXTURE, bonded.ENVIRONMENT,
               INPUTS / "settle-lj.top", INPUTS / "settle-lj.gro", INPUTS / "settle-lj.mdp",
               ROOT / "examples/phase2_constraint_pressure.rs", ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-core/Cargo.toml", ROOT / "gumol-sim/Cargo.toml", ROOT / "gumol-input/Cargo.toml"]
    sources += sorted((ROOT / "gumol-core/src").rglob("*.rs")) + sorted((ROOT / "gumol-sim/src").rglob("*.rs")) + sorted((ROOT / "gumol-input/src").rglob("*.rs"))
    pins = {str(p.relative_to(ROOT)): bonded.sha(p) for p in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        commands, cases = [], []
        def run(command, data=None):
            command = [str(x) for x in command]
            commands.append(command)
            proc = subprocess.run(command, cwd=base, env=env, input=data, text=True, capture_output=True, timeout=120, errors="replace")
            (base / f"command-{len(commands):03d}.log").write_text(proc.stdout + "\n" + proc.stderr)
            if proc.returncode:
                raise RuntimeError(f"command failed: {command}\n{proc.stderr[-4000:]}")
            return proc.stdout
        for index, dt in enumerate((0.1, 1.0, 2.0)):
            prefix = f"case-{index}"
            mdp = re.sub(r"(?m)^dt\s*=\s*[^\n]+", f"dt = {dt / 1000:.8f}", (INPUTS / "settle-lj.mdp").read_text())
            (base / f"{prefix}.mdp").write_text(mdp)
            gumol_state = json.loads(run([gumol, FIXTURE, str(dt)]))
            validate_gumol(gumol_state, dt)
            run([gmx, "grompp", "-f", f"{prefix}.mdp", "-c", INPUTS / "settle-lj.gro", "-p", INPUTS / "settle-lj.top", "-o", f"{prefix}.tpr", "-po", f"{prefix}-processed.mdp", "-maxwarn", "0"])
            run([gmx, "mdrun", "-s", f"{prefix}.tpr", "-deffnm", prefix, "-nt", "1", "-nb", "cpu"])
            if not re.search(r"(?m)^\s*Settle\s+\d", (base / f"{prefix}.log").read_text()):
                raise ValueError("GROMACS did not report SETTLE")
            run([gmx, "traj", "-s", f"{prefix}.tpr", "-f", f"{prefix}.trr", "-ox", f"{prefix}-position.xvg", "-ov", f"{prefix}-velocity.xvg", "-of", f"{prefix}-force.xvg", "-xvg", "none", "-fp"], "0\n")
            run([gmx, "energy", "-f", f"{prefix}.edr", "-o", f"{prefix}-pressure.xvg", "-xvg", "xmgrace", "-dp"], "\n".join(NAMES) + "\n0\n")
            pos, vel, force = (xvg(base / f"{prefix}-{kind}.xvg", 13) for kind in ("position", "velocity", "force"))
            pressure_path = base / f"{prefix}-pressure.xvg"
            pressure = xvg(pressure_path, 10)
            legends = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', pressure_path.read_text(), re.MULTILINE)
            if legends != [(str(i), name) for i, name in enumerate(NAMES)] or '@    yaxis  label "(bar)"' not in pressure_path.read_text():
                raise ValueError(f"unexpected pressure labels or units: {legends}")
            times = np.array([0.0, dt / 1000])
            if any(np.max(np.abs(values[:, 0] - times)) > 1e-8 for values in (pos, vel, force, pressure)):
                raise ValueError("mismatched endpoint times")
            gm = {"positions_nm": pos[:, 1:].reshape(2, 4, 3).tolist(), "velocities_nm_ps": vel[:, 1:].reshape(2, 4, 3).tolist(), "forces_kj_mol_nm": force[:, 1:].reshape(2, 4, 3).tolist(), "pressure_bar": pressure[:, 1:].reshape(2, 3, 3).tolist(), "times_ps": times.tolist()}
            checks = []
            for frame, label in enumerate(("initial", "final")):
                for field, conversion, limit in [("positions_nm", 10.0, 1e-5), ("velocities_nm_ps", 0.01, 1e-6), ("forces_kj_mol_nm", 1.0, 1e-5)]:
                    left = np.asarray(gumol_state[label][field])
                    right = np.asarray(gm[field][frame])
                    for atom in range(4):
                        for axis in range(3):
                            error = float(abs(left[atom, axis] - right[atom, axis]) * conversion)
                            checks.append({"frame": label, "quantity": field, "atom": atom, "axis": axis, "error": error, "limit": limit, "passed": error <= limit})
            gumol_average = (np.asarray(gumol_state["initial"]["uncorrected_stress_bar"]) + np.asarray(gumol_state["final"]["uncorrected_stress_bar"])) / 2
            gumol_average += np.asarray(gumol_state["step_average_constraint_virial_kj_mol"]) / gumol_state["volume_nm3"] * 16.60539067173847
            reference_average = np.mean(np.asarray(gm["pressure_bar"]), axis=0)
            pressure_checks = [{"i": i, "j": j, "gumol_bar": float(gumol_average[i, j]), "gromacs_bar": float(reference_average[i, j]), "error_bar": float(abs(gumol_average[i, j] - reference_average[i, j])), "limit_bar": 0.005, "passed": bool(abs(gumol_average[i, j] - reference_average[i, j]) <= 0.005)} for i in range(3) for j in range(3)]
            cases.append({"dt_fs": dt, "gumol": gumol_state, "gromacs": gm, "endpoint_checks": checks, "pressure_checks": pressure_checks})
        passed = all(c["passed"] for case in cases for c in case["endpoint_checks"] + case["pressure_checks"])
        hashes = {p.name: bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()}
        return {"status": "passed" if passed else "failed", "cases": cases, "commands": commands, "artifact_sha256": hashes}
    if args.work_dir:
        retained = str(args.work_dir.resolve())
        result = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-phase2-pressure-sync-") as d:
            result = evaluate(Path(d) / "run")
    if bonded.sha(gumol) != gumol_hash or bonded.sha(gmx) != launcher_hash or bonded.sha(actual) != expected or bonded.sha(library) != bonded.LIBRARY_SHA256 or any(bonded.sha(ROOT / p) != h for p,h in pins.items()):
        raise ValueError("source or executable changed during comparison")
    report = {"schema_version": 1, "status": result["status"], "purpose": "reused SETTLE/LJ candidate step-average pressure investigation", "input_sha256": pins, "gumol_executable_sha256": gumol_hash, "gromacs_launcher_sha256": launcher_hash, "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": bonded.LIBRARY_SHA256, "gromacs_version": version, "numpy_version": np.__version__, "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(), "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()), "execution_environment": {"OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"}, "temporary_artifact_directory": retained, "result": result,
              "build_command": ["cargo", "build", "--release", "-p", "gumol", "--example", "phase2_constraint_pressure"], "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/compare_phase02_constraint_pressure_sync.py", "--gumol", "target/release/examples/phase2_constraint_pressure", "--gmx", "PATH_TO_PINNED_GMX_D"],
              "limitations": "Reused small fixed-cell single-step SETTLE/LJ fixture; not thermostat, pressure coupling, membrane, long-term dynamics or independent completed-application validation."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        sys.exit(1)


if __name__ == "__main__":
    main()
