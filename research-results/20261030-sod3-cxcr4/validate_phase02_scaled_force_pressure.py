#!/usr/bin/env python3
"""Compare paired moving force-driven GROMACS pressure changes under scaling."""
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
from validate_phase02_scaled_force_impulses import BAR_PER_KJ_MOL_NM3, position_projection

ROOT, GATE = bonded.ROOT, bonded.GATE
PROTOCOL = GATE / "SCALED_FORCE_PRESSURE_PROTOCOL.md"
INPUTS = ROOT / "research-results/20261030-sod3-cxcr4/gates/20261105/dispersion"
TOP, GRO = INPUTS / "settle-lj.top", INPUTS / "settle-lj.gro"
MASS = np.array([15.9994, 1.008, 1.008, 12.])


def compare(off, on, dt):
    checks = []
    def add(name, value, limit, *, minimum=False):
        value = float(value)
        if not math.isfinite(value):
            raise ValueError("non-finite comparison")
        checks.append({"name": name, "value": value, "limit": limit, "relation": "gt" if minimum else "le",
                       "passed": value > limit if minimum else value <= limit})
    shapes = {"position": (2, 13), "velocity": (2, 13), "force": (2, 13), "box": (2, 7), "pressure": (2, 10)}
    arrays = []
    for item, name in ((off, "off"), (on, "on")):
        if item.get("mode") != name:
            raise ValueError("incorrect coupling mode")
        d = {}
        for key, shape in shapes.items():
            arr = np.asarray(item.get(key), dtype=float)
            if arr.shape != shape or not np.isfinite(arr).all() or np.any(np.abs(arr[:, 0] - [0, dt]) > 1e-10):
                raise ValueError(f"invalid {name} {key}")
            d[key] = arr
        if np.any(d["box"][:, 1:4] <= 0) or np.max(np.abs(d["box"][:, 4:])) > 1e-12:
            raise ValueError("invalid orthorhombic box")
        arrays.append(d)
    a, b = arrays
    for key in ("position", "velocity", "box"):
        add(f"initial_{key}_difference", np.max(np.abs(a[key][0] - b[key][0])), 1e-12)
    x0 = a["position"][1, 1:].reshape(4, 3)
    x1 = b["position"][1, 1:].reshape(4, 3)
    box0, box1 = a["box"][1, 1:4], b["box"][1, 1:4]
    scale = box1 / box0
    add("nonzero_scale", np.max(np.abs(scale - 1)), 1e-6, minimum=True)
    add("nonzero_force_kj_mol_nm", np.max(np.abs(a["force"][0, 1:])), 1e-5, minimum=True)
    add("nonzero_velocity_nm_ps", np.max(np.abs(a["velocity"][0, 1:])), 1e-5, minimum=True)
    for atom in range(4):
        for axis in range(3):
            add(f"scaled_position_A_{atom}_{axis}", abs(x1[atom, axis] - scale[axis] * x0[atom, axis]) * 10, 1e-7)
    projected, lambdas, old_r = position_projection(x0, box0, x1, box1, MASS)
    position_virial = np.einsum("c,ci,cj->ij", lambdas / dt**2, old_r, old_r)
    predicted = 2 * position_virial / np.prod(box1) * BAR_PER_KJ_MOL_NM3
    observed = b["pressure"][1, 1:].reshape(3, 3) - a["pressure"][1, 1:].reshape(3, 3)
    for i in range(3):
        for j in range(3):
            add(f"pressure_difference_bar_{i}_{j}", abs(predicted[i, j] - observed[i, j]), .005)
    add("omitted_impulse_signal_bar", np.max(np.abs(predicted)), .01, minimum=True)
    return {"status": "passed" if all(c["passed"] for c in checks) else "failed", "checks": checks, "scale": scale.tolist(),
            "predicted_pressure_difference_bar": predicted.tolist(), "observed_pressure_difference_bar": observed.tolist(),
            "projected_positions_nm": projected.tolist(), "position_virial_kj_mol": position_virial.tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmx", required=True, type=Path)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    env = {k: v for k, v in os.environ.items() if not k.startswith("LD_")}
    env["OMP_NUM_THREADS"] = "1"
    gmx = args.gmx.resolve(strict=True)
    launcher = bonded.sha(gmx)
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
    files = [Path(__file__).resolve(), Path(bonded.__file__).resolve(), Path(phase.__file__).resolve(),
             ROOT / "research-results/20261030-sod3-cxcr4/validate_phase02_scaled_force_impulses.py", PROTOCOL, TOP, GRO, bonded.ENVIRONMENT]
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
            runs = []
            for mode in ("off", "on"):
                name = f"{int(dt)}fs-{mode}"
                (base / f"{name}.mdp").write_text(phase.mdp(dt, mode))
                pre = run([gmx, "grompp", "-f", f"{name}.mdp", "-c", GRO, "-p", TOP, "-o", f"{name}.tpr", "-po", f"{name}-processed.mdp", "-maxwarn", "1"])
                warnings = re.findall(r"WARNING \d+ \[", pre.stderr)
                if (mode == "on" and (len(warnings) != 1 or "The Berendsen barostat does not generate any strictly correct ensemble" not in pre.stderr)) or (mode == "off" and warnings):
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
                runs.append({"mode": mode, **{kind: phase.rows(base / f"{name}-{kind}.xvg", 2, cols) for kind, cols in (("position", 13), ("velocity", 13), ("force", 13), ("box", 7), ("pressure", 10))}})
            cases.append({"dt_fs": dt, "off": runs[0], "on": runs[1], "comparison": compare(*runs, dt / 1000)})
        return {"status": "passed" if all(c["comparison"]["status"] == "passed" for c in cases) else "failed", "cases": cases,
                "commands": commands, "artifact_sha256": {p.name: bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()}}
    if args.work_dir:
        retained = str(args.work_dir.resolve())
        result = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-scaled-force-pressure-") as d:
            result = evaluate(Path(d) / "run")
    if bonded.sha(gmx) != launcher or bonded.sha(actual) != expected or bonded.sha(library) != bonded.LIBRARY_SHA256 or any(bonded.sha(ROOT / p) != h for p, h in pins.items()):
        raise ValueError("reference or sources changed during comparison")
    report = {"schema_version": 1, "status": result["status"], "input_sha256": pins, "gromacs_launcher_sha256": launcher,
              "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": bonded.LIBRARY_SHA256,
              "gromacs_version": version, "numpy_version": np.__version__, "environment": {"OMP_NUM_THREADS": "1"},
              "temporary_artifact_directory": retained, "result": result,
              "limitations": "Paired, reused moving force-driven fixture at one timestep; not a general pressure convention, feedback implementation or study validation."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
