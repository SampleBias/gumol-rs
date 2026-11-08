#!/usr/bin/env python3
"""Compare force-free rigid-body pressure to pinned GROMACS energy output."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

import validate_phase02_bonded_forces as bonded
import validate_phase02_barostat_output_phase as phase

ROOT, GATE = bonded.ROOT, bonded.GATE
PROTOCOL = GATE / "BAROSTAT_RIGID_PRESSURE_PROTOCOL.md"
PRIOR = GATE / "barostat-output-phase-reference.json"
MASS = np.array([16., 1., 1.])
BAR_PER_KJ_MOL_NM3 = 1e25 / 6.02214076e23


def rigid_pressure(positions, velocities, box):
    x, v, box = (np.asarray(a, dtype=float) for a in (positions, velocities, box))
    if x.shape != (3, 3) or v.shape != (3, 3) or box.shape != (3,) or not all(np.isfinite(a).all() for a in (x, v, box)) or np.any(box <= 0):
        raise ValueError("invalid rigid-body state")
    center = np.sum(MASS[:, None] * x, axis=0) / MASS.sum()
    center_v = np.sum(MASS[:, None] * v, axis=0) / MASS.sum()
    r, relative_v = x - center, v - center_v
    pairs = ((0, 1, .1), (0, 2, .1), (1, 2, math.sqrt(.02)))
    for a, b, target in pairs:
        delta, dv = x[a] - x[b], v[a] - v[b]
        if abs(np.linalg.norm(delta) - target) > 1e-8 or abs(np.dot(delta, dv)) > 1e-9:
            raise ValueError("water is not in a rigid tangential state")
    inertia = sum(MASS[i] * (np.dot(r[i], r[i]) * np.eye(3) - np.outer(r[i], r[i])) for i in range(3))
    if not np.isfinite(np.linalg.cond(inertia)) or np.linalg.cond(inertia) > 1e8:
        raise ValueError("ill-conditioned inertia tensor")
    angular_momentum = np.sum(np.cross(r, MASS[:, None] * relative_v), axis=0)
    omega = np.linalg.solve(inertia, angular_momentum)
    if np.max(np.abs(relative_v - np.cross(omega, r))) > 1e-8:
        raise ValueError("velocity is not rigid-body rotation")
    alpha = np.linalg.solve(inertia, -np.cross(omega, inertia @ omega))
    acceleration = np.cross(alpha, r) + np.cross(omega, np.cross(omega, r))
    kinetic = np.einsum("i,ij,ik->jk", MASS, v, v)
    virial = np.einsum("i,ij,ik->jk", MASS, r, acceleration)
    factor = BAR_PER_KJ_MOL_NM3 / float(np.prod(box))
    return {"pressure_bar": ((kinetic + virial) * factor).tolist(), "kinetic_only_bar": (kinetic * factor).tolist(),
            "constraint_virial_bar": (virial * factor).tolist(), "omega_ps_inv": omega.tolist(),
            "alpha_ps2_inv": alpha.tolist(), "inertia_condition": float(np.linalg.cond(inertia))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmx", required=True, type=Path)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    env = {k: v for k, v in os.environ.items() if not k.startswith("LD_")}
    env["OMP_NUM_THREADS"] = "1"
    gmx = args.gmx.resolve(strict=True)
    launcher_hash = bonded.sha(gmx)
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
    inputs = [Path(__file__).resolve(), Path(bonded.__file__).resolve(), Path(phase.__file__).resolve(),
              PROTOCOL, PRIOR, phase.GRO, phase.TOP, bonded.ENVIRONMENT]
    pins = {str(p.relative_to(ROOT)): bonded.sha(p) for p in inputs}
    prior = json.loads(PRIOR.read_text())
    if prior["status"] != "passed" or [c["dt_fs"] for c in prior["result"]["cases"]] != [1., 2.]:
        raise ValueError("unexpected output phase reference")
    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        commands, cases = [], []
        def run(command, data=None):
            command = [str(x) for x in command]
            commands.append(command)
            proc = subprocess.run(command, cwd=base, env=env, input=data, text=True, capture_output=True, timeout=120, errors="replace")
            (base / f"command-{len(commands):03}.log").write_text(proc.stdout + "\n" + proc.stderr)
            if proc.returncode:
                raise RuntimeError(f"failed {command}: {proc.stderr[-4000:]}")
            return proc
        for case in prior["result"]["cases"]:
            dt = case["dt_fs"]
            name = f"{int(dt)}fs"
            (base / f"{name}.mdp").write_text(phase.mdp(dt, "off"))
            pre = run([gmx, "grompp", "-f", f"{name}.mdp", "-c", phase.GRO, "-p", phase.TOP, "-o", f"{name}.tpr", "-po", f"{name}-processed.mdp"])
            if re.search(r"WARNING \d+ \[", pre.stderr):
                raise ValueError("unexpected preprocessing warning")
            run([gmx, "mdrun", "-s", f"{name}.tpr", "-deffnm", name, "-nt", "1", "-nb", "cpu"])
            log = (base / f"{name}.log").read_text()
            if "Using the modular simulator." not in log or not re.search(r"(?im)^\s*settle\s+\d", log):
                raise ValueError("reference engine did not use expected path")
            run([gmx, "traj", "-s", f"{name}.tpr", "-f", f"{name}.trr", "-ox", f"{name}-position.xvg", "-ov", f"{name}-velocity.xvg", "-ob", f"{name}-box.xvg", "-xvg", "none", "-fp"], "0\n")
            names = [f"Pres-{i}{j}" for i in "XYZ" for j in "XYZ"]
            run([gmx, "energy", "-f", f"{name}.edr", "-o", f"{name}-pressure.xvg", "-xvg", "xmgrace", "-dp"], "\n".join(names) + "\n0\n")
            text = (base / f"{name}-pressure.xvg").read_text()
            legends = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', text, re.MULTILINE)
            if legends != [(str(i), n) for i, n in enumerate(names)] or '@    yaxis  label "(bar)"' not in text:
                raise ValueError("unexpected pressure labels or units")
            pos = phase.rows(base / f"{name}-position.xvg", 2, 10)
            vel = phase.rows(base / f"{name}-velocity.xvg", 2, 10)
            boxes = phase.rows(base / f"{name}-box.xvg", 2, 7)
            pressure = phase.rows(base / f"{name}-pressure.xvg", 2, 10)
            if any(abs(v) > 1e-12 for row in boxes for v in row[4:]):
                raise ValueError("unexpected cell shear")
            recorded = case["pressure_off"]
            for key, new in (("position", pos), ("velocity", vel), ("box", [row[:4] for row in boxes])):
                if np.max(np.abs(np.array(new) - np.array(recorded[key]))) > 1e-12:
                    raise ValueError("repeated trajectory differs from recorded control")
            if any(abs(rows[1][0] - dt / 1000) > 1e-10 for rows in (pos, vel, boxes, pressure)):
                raise ValueError("mismatched time")
            result = rigid_pressure(np.array(pos[1][1:]).reshape(3, 3), np.array(vel[1][1:]).reshape(3, 3), boxes[1][1:4])
            observed = np.array(pressure[1][1:]).reshape(3, 3)
            predicted = np.array(result["pressure_bar"])
            errors = np.abs(predicted - observed)
            sensitivity = float(np.max(np.abs(np.array(result["kinetic_only_bar"]) - predicted)))
            cases.append({"dt_fs": dt, "reference_pressure_bar": observed.tolist(), "independent": result,
                          "absolute_errors_bar": errors.tolist(), "max_error_bar": float(np.max(errors)),
                          "negative_control_max_difference_bar": sensitivity,
                          "passed": bool(np.max(errors) <= 5e-6 and sensitivity > 2e-5)})
        return {"status": "passed" if all(c["passed"] for c in cases) else "failed", "cases": cases, "commands": commands,
                "artifact_sha256": {p.name: bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()}}
    if args.work_dir:
        retained = str(args.work_dir.resolve())
        result = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-rigid-pressure-") as d:
            result = evaluate(Path(d) / "run")
    if bonded.sha(gmx) != launcher_hash or bonded.sha(actual) != expected or bonded.sha(library) != bonded.LIBRARY_SHA256 or any(bonded.sha(ROOT / p) != h for p, h in pins.items()):
        raise ValueError("input or reference changed during run")
    report = {"schema_version": 1, "status": result["status"], "input_sha256": pins, "gromacs_launcher_sha256": launcher_hash,
              "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": bonded.LIBRARY_SHA256,
              "gromacs_version": version, "numpy_version": np.__version__, "environment": {"OMP_NUM_THREADS": "1"},
              "temporary_artifact_directory": retained, "result": result,
              "limitations": "Reused force-free rotating water; continuous reference, not variable-cell feedback or study validation."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
