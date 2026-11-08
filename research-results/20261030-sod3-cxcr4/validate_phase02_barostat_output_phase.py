#!/usr/bin/env python3
"""Investigate saved coordinate phase using moving-water pressure controls."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

import validate_phase02_bonded_forces as bonded

ROOT, GATE = bonded.ROOT, bonded.GATE
PROTOCOL = GATE / "BAROSTAT_OUTPUT_PHASE_PROTOCOL.md"
GRO = GATE / "barostat-output-phase-water.gro"
TOP = GATE / "barostat-feedback-water.top"


def rows(path, n, cols):
    data = [[float(v) for v in line.split()] for line in path.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith(("#", "@"))]
    if len(data) != n or any(len(row) != cols or not all(math.isfinite(v) for v in row) for row in data):
        raise ValueError(f"invalid data in {path}")
    return data


def compare(off, on, dt):
    checks = []
    if not math.isfinite(dt) or dt <= 0 or off.get("mode") != "off" or on.get("mode") != "on":
        raise ValueError("invalid timestep or pressure control identity")
    for output in (off, on):
        for name, columns in (("position", 10), ("velocity", 10), ("box", 4)):
            data = output.get(name)
            if not isinstance(data, list) or len(data) != 2 or any(
                not isinstance(row, list) or len(row) != columns or any(
                    type(v) not in (int, float) or not math.isfinite(v) for v in row
                ) for row in data
            ):
                raise ValueError(f"invalid {name} rows")
        if any(v <= 0 for row in output["box"] for v in row[1:]):
            raise ValueError("nonpositive box length")
    def add(name, value, limit, relation="le"):
        if not math.isfinite(value):
            raise ValueError("non-finite comparison")
        passed = value <= limit if relation == "le" else value > limit
        checks.append({"name": name, "value": value, "limit": limit, "relation": relation, "passed": passed})
    for output in (off, on):
        for frame, time in enumerate((0.0, dt / 1000)):
            for name in ("position", "velocity", "box"):
                add(f"{output['mode']}_{name}_time_{frame}", abs(output[name][frame][0] - time), 1e-10)
    for name in ("position", "velocity", "box"):
        for i, (a, b) in enumerate(zip(off[name][0], on[name][0])):
            add(f"initial_{name}_{i}", abs(a - b), 1e-12)
    initial = {"position": [1.2, 1.3, 1.4, 1.26, 1.38, 1.4, 1.152, 1.336, 1.48],
               "velocity": [0.02, -0.01, 0.015, -0.02, 0.02, 0.015, 0.002, -0.034, 0.015],
               "box": [4.0, 4.0, 4.0]}
    for name, expected in initial.items():
        for i, (actual, value) in enumerate(zip(off[name][0][1:], expected)):
            add(f"fixture_{name}_{i}", abs(actual - value), 1e-12)
    scales = [on["box"][1][i + 1] / off["box"][1][i + 1] for i in range(3)]
    if any(not math.isfinite(v) or v <= 0 for v in scales):
        raise ValueError("invalid cell scale")
    add("nontrivial_scale", max(abs(v - 1) for v in scales), 1e-6, "gt")
    p_off, p_on = off["position"][1][1:], on["position"][1][1:]
    for atom in range(3):
        for axis in range(3):
            i = 3 * atom + axis
            add(f"scaled_position_A_{atom}_{axis}", abs(p_on[i] - scales[axis] * p_off[i]) * 10, 1e-7)
    def distance(coords, a, b):
        return 10 * math.sqrt(sum((coords[3*a+k] - coords[3*b+k]) ** 2 for k in range(3)))
    pairs = [(0, 1, 1.0), (0, 2, 1.0), (1, 2, math.sqrt(2))]
    off_lengths = [distance(p_off, a, b) for a, b, _ in pairs]
    on_lengths = [distance(p_on, a, b) for a, b, _ in pairs]
    for i, ((_, _, target), length) in enumerate(zip(pairs, off_lengths)):
        add(f"off_distance_A_{i}", abs(length - target), 1e-7)
    add("on_distance_deviation_A", max(abs(length - target) for length, (_, _, target) in zip(on_lengths, pairs)), 1e-5, "gt")
    return {"dt_fs": dt, "status": "passed" if all(x["passed"] for x in checks) else "failed",
            "scales": scales, "off_distances_A": off_lengths, "on_distances_A": on_lengths,
            "checks": checks, "pressure_off": off, "pressure_on": on}


def mdp(dt, mode):
    coupling = "pcoupl = no\n" if mode == "off" else """pcoupl = Berendsen
pcoupltype = semiisotropic
nstpcouple = 1
tau-p = 1.25
compressibility = 0.005 0.005
ref-p = 150 75
"""
    return f"""integrator = md-vv
dt = {dt / 1000}
nsteps = 1
cutoff-scheme = Verlet
nstlist = 1
verlet-buffer-tolerance = -1
rlist = 1.0
coulombtype = Cut-off
coulomb-modifier = None
rcoulomb = 1.0
vdwtype = Cut-off
vdw-modifier = None
rvdw = 1.0
DispCorr = no
pbc = xyz
constraints = none
comm-mode = none
tcoupl = no
{coupling}nstenergy = 1
nstcalcenergy = 1
nstlog = 1
nstxout = 1
nstvout = 1
nstfout = 1
gen-vel = no
continuation = yes
"""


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
        raise ValueError("reference binary or library differs from the pin")
    deps = subprocess.check_output(["ldd", str(actual)], env=env, text=True)
    resolved = [line.strip().split()[2] for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(resolved) != 1 or Path(resolved[0]).resolve() != library.resolve():
        raise ValueError("unexpected reference library")
    sources = [Path(__file__).resolve(), Path(bonded.__file__).resolve(), PROTOCOL, GRO, TOP, bonded.ENVIRONMENT]
    pins = {str(p.relative_to(ROOT)): bonded.sha(p) for p in sources}
    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        commands = []
        def run(command, data=None):
            command = [str(x) for x in command]
            commands.append(command)
            proc = subprocess.run(command, cwd=base, env=env, input=data, text=True, capture_output=True, timeout=120, errors="replace")
            (base / f"command-{len(commands):03}.log").write_text(proc.stdout + "\n" + proc.stderr)
            if proc.returncode:
                raise RuntimeError(f"failed {command}: {proc.stderr[-5000:]}")
            return proc
        cases = []
        for dt in (1.0, 2.0):
            outputs = []
            for mode in ("off", "on"):
                name = f"{int(dt)}fs-{mode}"
                (base / f"{name}.mdp").write_text(mdp(dt, mode))
                pre = run([gmx, "grompp", "-f", f"{name}.mdp", "-c", GRO, "-p", TOP, "-o", f"{name}.tpr", "-po", f"{name}-processed.mdp", "-maxwarn", "1"])
                warnings = re.findall(r"WARNING \d+ \[", pre.stderr)
                if (mode == "on" and (len(warnings) != 1 or "The Berendsen barostat does not generate any strictly correct ensemble" not in pre.stderr)) or (mode == "off" and warnings):
                    raise ValueError(f"unexpected GROMACS warning: {pre.stderr[-4000:]}")
                run([gmx, "mdrun", "-s", f"{name}.tpr", "-deffnm", name, "-nt", "1", "-nb", "cpu"])
                log = (base / f"{name}.log").read_text()
                if not re.search(r"(?im)^\s*settle\s+\d", log) or "Using the modular simulator." not in log:
                    raise ValueError("reference did not report SETTLE and modular simulator")
                run([gmx, "traj", "-s", f"{name}.tpr", "-f", f"{name}.trr", "-ox", f"{name}-position.xvg", "-ov", f"{name}-velocity.xvg", "-ob", f"{name}-box.xvg", "-xvg", "none", "-fp"], "0\n")
                box = rows(base / f"{name}-box.xvg", 2, 7)
                if any(abs(v) > 1e-12 for row in box for v in row[4:]):
                    raise ValueError("unexpected box shear")
                outputs.append({"mode": mode, "position": rows(base / f"{name}-position.xvg", 2, 10),
                                "velocity": rows(base / f"{name}-velocity.xvg", 2, 10), "box": [row[:4] for row in box]})
            cases.append(compare(*outputs, dt))
        return {"status": "passed" if all(x["status"] == "passed" for x in cases) else "failed", "cases": cases,
                "commands": commands, "artifact_sha256": {p.name: bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()}}
    if args.work_dir:
        retained = str(args.work_dir.resolve())
        result = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-phase2-output-phase-") as d:
            result = evaluate(Path(d) / "run")
    if bonded.sha(gmx) != launcher_hash or bonded.sha(actual) != expected or bonded.sha(library) != bonded.LIBRARY_SHA256 or any(bonded.sha(ROOT / p) != h for p, h in pins.items()):
        raise ValueError("sources or reference changed during comparison")
    report = {"schema_version": 1, "status": result["status"], "purpose": "GROMACS saved coordinate phase investigation",
              "input_sha256": pins, "gromacs_launcher_sha256": launcher_hash, "gromacs_actual_binary_sha256": expected,
              "gromacs_library_sha256": bonded.LIBRARY_SHA256, "gromacs_version": version, "environment": {"OMP_NUM_THREADS": "1"},
              "temporary_artifact_directory": retained, "result": result,
              "limitations": "First-step moving synthetic water; pressure convention, longer runs, thermostat, realistic forces and study systems not validated."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
