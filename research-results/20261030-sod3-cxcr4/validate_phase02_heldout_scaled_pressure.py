#!/usr/bin/env python3
"""Prospective multi-step moving-water scaling pressure investigation."""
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
import validate_phase02_scaled_force_pressure as prior
from validate_phase02_scaled_force_impulses import BAR_PER_KJ_MOL_NM3, TARGET, jacobian, position_projection

ROOT, GATE = bonded.ROOT, bonded.GATE
PROTOCOL = GATE / "SCALED_FORCE_HELDOUT_PROTOCOL.md"
GRO = GATE / "scaled-force-heldout.gro"
GENERATOR = ROOT / "research-results/20261030-sod3-cxcr4/generate_phase02_heldout_water.py"


def compare(off, on, dt):
    checks = []
    def add(name, value, limit, minimum=False):
        value = float(value)
        if not math.isfinite(value):
            raise ValueError("non-finite comparison")
        checks.append({"name": name, "value": value, "limit": limit, "relation": "gt" if minimum else "le", "passed": value > limit if minimum else value <= limit})
    expected_shapes = {"position": (4, 13), "velocity": (4, 13), "force": (4, 13), "box": (4, 7), "pressure": (4, 10)}
    results = []
    for item, name in ((off, "off"), (on, "on")):
        if item.get("mode") != name:
            raise ValueError("unexpected mode")
        d = {}
        for key, shape in expected_shapes.items():
            data = np.asarray(item.get(key), dtype=float)
            if data.shape != shape or not np.isfinite(data).all() or np.max(np.abs(data[:, 0] - np.arange(4) * dt)) > 1e-10:
                raise ValueError(f"invalid {name} {key}")
            d[key] = data
        if np.any(d["box"][:, 1:4] <= 0) or np.max(np.abs(d["box"][:, 4:])) > 1e-12:
            raise ValueError("invalid orthorhombic box")
        results.append(d)
    a, b = results
    for key in ("position", "velocity", "force", "box"):
        add(f"initial_{key}_difference", np.max(np.abs(a[key][0] - b[key][0])), 1e-12)
    fixture_rows = [line[20:].split() for line in GRO.read_text().splitlines()[2:6]]
    if len(fixture_rows) != 4 or any(len(row) != 6 for row in fixture_rows):
        raise ValueError("invalid held-out fixture")
    fixture_positions = np.array([[float(v) for v in row[:3]] for row in fixture_rows])
    if not np.isfinite(fixture_positions).all():
        raise ValueError("non-finite fixture positions")
    add("initial_fixture_position_nm", np.max(np.abs(a["position"][0, 1:].reshape(4, 3) - fixture_positions)), 1e-9)
    add("initial_fixture_box_nm", np.max(np.abs(a["box"][0, 1:4] - 3.0)), 1e-12)
    add("initial_force_kj_mol_nm", np.max(np.abs(a["force"][0, 1:])), 1e-5, True)
    add("initial_velocity_nm_ps", np.max(np.abs(a["velocity"][0, 1:])), 1e-5, True)
    frames = []
    for step in range(1, 4):
        x = b["position"][step, 1:].reshape(4, 3)
        box = b["box"][step, 1:4]
        previous_box = b["box"][step-1, 1:4]
        scale = box / previous_box
        add(f"scale_{step}", np.max(np.abs(scale - 1)), 1e-6, True)
        prescale_x, prescale_box = x / scale, box / scale
        r, _ = jacobian(prescale_x, prescale_box)
        for k, error in enumerate(np.abs(np.linalg.norm(r, axis=1) - TARGET) * 10):
            add(f"pre_scale_distance_A_{step}_{k}", error, 1e-7)
        projected, lambdas, old_r = position_projection(prescale_x, prescale_box, x, box, prior.MASS)
        virial = np.einsum("c,ci,cj->ij", lambdas / dt**2, old_r, old_r)
        predicted = 2 * virial / np.prod(box) * BAR_PER_KJ_MOL_NM3
        observed = b["pressure"][step, 1:].reshape(3, 3) - a["pressure"][step, 1:].reshape(3, 3)
        for i in range(3):
            for j in range(3):
                add(f"pressure_bar_{step}_{i}_{j}", abs(predicted[i, j] - observed[i, j]), .005)
        add(f"omitted_impulse_signal_bar_{step}", np.max(np.abs(predicted)), .01, True)
        frames.append({"step": step, "scale": scale.tolist(), "pre_scale_positions_nm": prescale_x.tolist(),
                       "projected_positions_nm": projected.tolist(), "position_virial_kj_mol": virial.tolist(),
                       "predicted_pressure_difference_bar": predicted.tolist(), "observed_pressure_difference_bar": observed.tolist()})
    return {"status": "passed" if all(c["passed"] for c in checks) else "failed", "checks": checks, "frames": frames}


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
    if subprocess.check_output([sys.executable, str(GENERATOR)], text=True) != GRO.read_text():
        raise ValueError("held-out fixture differs from generator")
    files = [Path(__file__).resolve(), Path(bonded.__file__).resolve(), Path(phase.__file__).resolve(), Path(prior.__file__).resolve(),
             ROOT / "research-results/20261030-sod3-cxcr4/validate_phase02_scaled_force_impulses.py", PROTOCOL, GENERATOR, GRO, prior.TOP, bonded.ENVIRONMENT]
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
                mdp = phase.mdp(dt, mode)
                for before, after in (("nsteps = 1", "nsteps = 3"), ("tau-p = 1.25", "tau-p = 1.1"), ("compressibility = 0.005 0.005", "compressibility = 0.004 0.004"), ("ref-p = 150 75", "ref-p = 120 80")):
                    if before in mdp:
                        if mdp.count(before) != 1:
                            raise ValueError("ambiguous generated setting")
                        mdp = mdp.replace(before, after)
                    elif before == "nsteps = 1" or mode == "on":
                        raise ValueError("missing generated setting")
                (base / f"{name}.mdp").write_text(mdp)
                pre = run([gmx, "grompp", "-f", f"{name}.mdp", "-c", GRO, "-p", prior.TOP, "-o", f"{name}.tpr", "-po", f"{name}-processed.mdp", "-maxwarn", "1"])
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
                runs.append({"mode": mode, **{kind: phase.rows(base / f"{name}-{kind}.xvg", 4, cols) for kind, cols in (("position", 13), ("velocity", 13), ("force", 13), ("box", 7), ("pressure", 10))}})
            cases.append({"dt_fs": dt, "off": runs[0], "on": runs[1], "comparison": compare(*runs, dt / 1000)})
        return {"status": "passed" if all(c["comparison"]["status"] == "passed" for c in cases) else "failed", "cases": cases,
                "commands": commands, "artifact_sha256": {p.name: bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()}}
    if args.work_dir:
        retained = str(args.work_dir.resolve())
        result = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-heldout-scaled-pressure-") as d:
            result = evaluate(Path(d) / "run")
    if bonded.sha(gmx) != launcher or bonded.sha(actual) != expected or bonded.sha(library) != bonded.LIBRARY_SHA256 or any(bonded.sha(ROOT / p) != h for p, h in pins.items()):
        raise ValueError("inputs changed during comparison")
    report = {"schema_version": 1, "status": result["status"], "input_sha256": pins, "gromacs_launcher_sha256": launcher,
              "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": bonded.LIBRARY_SHA256,
              "gromacs_version": version, "numpy_version": np.__version__, "environment": {"OMP_NUM_THREADS": "1"},
              "temporary_artifact_directory": retained, "result": result,
              "limitations": "Synthetic three-step paired GROMACS trajectory; tests only a scaling-pressure difference hypothesis, not complete barostat feedback or study readiness."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
