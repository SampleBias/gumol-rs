#!/usr/bin/env python3
"""Compare constrained barostat outputs at matching GROMACS timestamps."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import validate_phase02_bonded_forces as bonded

ROOT, GATE = bonded.ROOT, bonded.GATE
PROTOCOL = GATE / "BAROSTAT_TIME_SYNC_PROTOCOL.md"
TOP, GRO = GATE / "barostat-time-sync.top", GATE / "barostat-time-sync.gro"


def xvg(path, columns):
    rows = [[float(v) for v in line.split()] for line in path.read_text().splitlines() if line.strip() and not line.lstrip().startswith(("#", "@"))]
    if len(rows) != 4 or any(len(row) != columns or not all(math.isfinite(x) for x in row) for row in rows):
        raise ValueError(f"invalid xvg shape or nonfinite values: {path}")
    return rows


def legend(path, names, unit):
    text = path.read_text()
    labels = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', text, re.MULTILINE)
    if labels != [(str(i), name) for i, name in enumerate(names)] or f'@    yaxis  label "({unit})"' not in text:
        raise ValueError(f"unexpected xvg labels/units in {path}: {labels}")


def numeric_tree(value):
    if type(value) in (int, float):
        return math.isfinite(value)
    if isinstance(value, list):
        return all(numeric_tree(item) for item in value)
    if isinstance(value, dict):
        return all(numeric_tree(item) for item in value.values())
    return value is None


def validate_gumol(data, dt, mode):
    if not isinstance(data, dict) or set(data) != {"schema_version", "dt_fs", "coupling", "frames"} or type(data["schema_version"]) is not int or data["schema_version"] != 1 or type(data["dt_fs"]) not in (int, float) or data["dt_fs"] != dt or data["coupling"] != mode or not isinstance(data["frames"], list) or len(data["frames"]) != 4:
        raise ValueError("invalid Gumol result identity")
    def array(value, shape, name):
        if not isinstance(value, list) or len(value) != shape[0]:
            raise ValueError(f"invalid {name} shape")
        if len(shape) == 1:
            if any(type(x) not in (int, float) or not math.isfinite(x) for x in value):
                raise ValueError(f"invalid {name} value")
        else:
            for row in value:
                array(row, shape[1:], name)

    for step, frame in enumerate(data["frames"]):
        if not isinstance(frame, dict) or set(frame) != {"step", "time_ps", "cell_a", "positions_a", "velocities_a_fs", "pressure_bar", "trace"} or type(frame["step"]) is not int or frame["step"] != step or not math.isclose(frame["time_ps"], step * dt / 1000.0, rel_tol=0.0, abs_tol=1e-12):
            raise ValueError("invalid Gumol frame")
        for key, shape in (("cell_a", (3,)), ("positions_a", (2, 3)), ("velocities_a_fs", (2, 3))):
            array(frame[key], shape, key)
        if any(v <= 0 for v in frame["cell_a"]):
            raise ValueError("invalid cell lengths")
        if type(frame["pressure_bar"]) not in (int, float) or not math.isfinite(frame["pressure_bar"]):
            raise ValueError("invalid pressure")
        if step == 0:
            if frame["trace"] is not None:
                raise ValueError("initial frame must have no trace")
        else:
            trace = frame["trace"]
            required = {"timestep_fs", "previous_cell_a", "current_cell_a", "applied_scale", "next_scale", "feedback_tensor_bar", "feedback_positions_a", "feedback_velocities_a_fs", "constraint_impulse"}
            if not isinstance(trace, dict) or set(trace) != required or not numeric_tree(trace) or not isinstance(trace["constraint_impulse"], dict) or trace["timestep_fs"] != dt:
                raise ValueError("invalid completed-step trace")
            if set(trace["constraint_impulse"]) != {"position_virial_kj_mol", "velocity_virial_kj_mol", "sum_virial_kj_mol"}:
                raise ValueError("invalid constraint impulse fields")
            for key in ("previous_cell_a", "current_cell_a"):
                array(trace[key], (3,), key)
            for key in ("applied_scale", "next_scale", "feedback_tensor_bar"):
                array(trace[key], (3, 3), key)
            for key in ("feedback_positions_a", "feedback_velocities_a_fs"):
                array(trace[key], (2, 3), key)
            for key in ("position_virial_kj_mol", "velocity_virial_kj_mol", "sum_virial_kj_mol"):
                array(trace["constraint_impulse"][key], (3, 3), key)
            previous = data["frames"][step - 1]["cell_a"]
            for i in range(3):
                if abs(trace["previous_cell_a"][i] - previous[i]) > 1e-10 or abs(trace["current_cell_a"][i] - frame["cell_a"][i]) > 1e-10 or abs(previous[i] * trace["applied_scale"][i][i] - frame["cell_a"][i]) > 1e-10:
                    raise ValueError("barostat trace cell or applied scale mismatch")
                for j in range(3):
                    impulse = trace["constraint_impulse"]
                    if i != j and abs(trace["applied_scale"][i][j]) > 1e-12:
                        raise ValueError("unexpected shear in diagnostic")
                    if abs(impulse["position_virial_kj_mol"][i][j] + impulse["velocity_virial_kj_mol"][i][j] - impulse["sum_virial_kj_mol"][i][j]) > 1e-9:
                        raise ValueError("constraint impulse components do not sum")
            for atom in range(2):
                for axis in range(3):
                    if abs(trace["feedback_positions_a"][atom][axis] - frame["positions_a"][atom][axis]) > 1e-10:
                        raise ValueError("feedback positions differ from completed positions")


def mdp(dt, mode):
    reference = "100" if mode == "isotropic" else "100 100"
    compressibility = "0.01" if mode == "isotropic" else "0.01 0.01"
    coupling = "isotropic" if mode == "isotropic" else "semiisotropic"
    return f"""integrator = md-vv
dt = {dt / 1000.0}
nsteps = 3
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
constraint-algorithm = lincs
lincs-order = 8
lincs-iter = 2
comm-mode = none
tcoupl = no
pcoupl = Berendsen
pcoupltype = {coupling}
nstpcouple = 1
tau-p = 1.0
compressibility = {compressibility}
ref-p = {reference}
nstenergy = 1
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
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    env = {k: v for k, v in os.environ.items() if not k.startswith("LD_")}
    env.update(OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gh, lh = bonded.sha(gumol), bonded.sha(gmx)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(bonded.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = actual.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if bonded.sha(actual) != expected or actual.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or bonded.sha(library) != bonded.LIBRARY_SHA256:
        raise ValueError("GROMACS binary or library is not pinned")
    deps = subprocess.check_output(["ldd", str(actual)], env=env, text=True)
    lines = [line.strip() for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(lines) != 1 or Path(lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("unexpected GROMACS library resolution")
    sources = [Path(__file__).resolve(), Path(bonded.__file__).resolve(), PROTOCOL, TOP, GRO, bonded.ENVIRONMENT, ROOT / "examples/phase2_barostat_timing.rs", ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-core/Cargo.toml", ROOT / "gumol-sim/Cargo.toml", ROOT / "gumol-input/Cargo.toml"]
    sources += sorted((ROOT / "gumol-core/src").rglob("*.rs")) + sorted((ROOT / "gumol-sim/src").rglob("*.rs")) + sorted((ROOT / "gumol-input/src").rglob("*.rs"))
    pins = {str(p.relative_to(ROOT)): bonded.sha(p) for p in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        commands, cases = [], []
        def run(command, data=None):
            command = [str(v) for v in command]
            commands.append(command)
            p = subprocess.run(command, cwd=base, env=env, input=data, capture_output=True, text=True, timeout=120, errors="replace")
            (base / f"command-{len(commands):03d}.log").write_text(p.stdout + "\n" + p.stderr)
            if p.returncode:
                raise RuntimeError(f"command failed: {command}\n{p.stderr[-5000:]}")
            return p
        for dt in (1.0, 2.0):
            for mode in ("isotropic", "semi_isotropic"):
                prefix = f"{int(dt)}fs-{mode}"
                (base / f"{prefix}.mdp").write_text(mdp(dt, mode))
                gumol_data = json.loads(run([gumol, str(dt), mode]).stdout)
                validate_gumol(gumol_data, dt, mode)
                pre = run([gmx, "grompp", "-f", f"{prefix}.mdp", "-c", GRO, "-p", TOP, "-o", f"{prefix}.tpr", "-po", f"{prefix}-processed.mdp", "-maxwarn", "1"])
                if pre.stderr.count("WARNING 1 ") != 1 or "The Berendsen barostat does not generate any strictly correct ensemble" not in pre.stderr:
                    raise ValueError(f"unexpected GROMACS warning: {pre.stderr[-4000:]}")
                run([gmx, "mdrun", "-s", f"{prefix}.tpr", "-deffnm", prefix, "-nt", "1", "-nb", "cpu"])
                if not re.search(r"(?im)^\s*lincs\s+\d", (base / f"{prefix}.log").read_text()):
                    raise ValueError("GROMACS did not report LINCS")
                run([gmx, "traj", "-s", f"{prefix}.tpr", "-f", f"{prefix}.trr", "-ox", f"{prefix}-position.xvg", "-ov", f"{prefix}-velocity.xvg", "-xvg", "none", "-fp"], "0\n")
                run([gmx, "energy", "-f", f"{prefix}.edr", "-o", f"{prefix}-box.xvg", "-xvg", "xmgrace", "-dp"], "Box-X\nBox-Y\nBox-Z\n0\n")
                run([gmx, "energy", "-f", f"{prefix}.edr", "-o", f"{prefix}-pressure.xvg", "-xvg", "xmgrace", "-dp"], "Pressure\n0\n")
                box_path, pressure_path = base / f"{prefix}-box.xvg", base / f"{prefix}-pressure.xvg"
                legend(box_path, ["Box-X", "Box-Y", "Box-Z"], "nm")
                legend(pressure_path, ["Pressure"], "bar")
                positions, velocities, boxes, pressures = (xvg(base / f"{prefix}-{kind}.xvg", columns) for kind, columns in (("position", 7), ("velocity", 7), ("box", 4), ("pressure", 2)))
                checks, reference = [], []
                for step in range(4):
                    time = step * dt / 1000.0
                    if any(abs(rows[step][0] - time) > 1e-8 for rows in (positions, velocities, boxes, pressures)):
                        raise ValueError("GROMACS time labels do not match expected steps")
                    ref = {"step": step, "time_ps": time, "cell_a": [v * 10.0 for v in boxes[step][1:]], "positions_a": [[positions[step][1+3*i+j] * 10.0 for j in range(3)] for i in range(2)], "velocities_a_fs": [[velocities[step][1+3*i+j] * 0.01 for j in range(3)] for i in range(2)], "pressure_bar": pressures[step][1]}
                    reference.append(ref)
                    actual_frame = gumol_data["frames"][step]
                    def add(name, index, a, b, limit):
                        error = abs(a - b)
                        checks.append({"step": step, "quantity": name, "index": index, "gumol": a, "gromacs": b, "error": error, "limit": limit, "passed": error <= limit})
                    for axis in range(3):
                        add("cell_a", [axis], actual_frame["cell_a"][axis], ref["cell_a"][axis], 1e-6)
                        for atom in range(2):
                            add("position_a", [atom, axis], actual_frame["positions_a"][atom][axis], ref["positions_a"][atom][axis], 1e-5)
                            add("velocity_a_fs", [atom, axis], actual_frame["velocities_a_fs"][atom][axis], ref["velocities_a_fs"][atom][axis], 1e-6)
                    add("pressure_bar", [], actual_frame["pressure_bar"], ref["pressure_bar"], 0.005)
                cases.append({"dt_fs": dt, "mode": mode, "gumol": gumol_data, "gromacs": reference, "checks": checks, "failed": sum(not c["passed"] for c in checks)})
        status = "passed" if all(case["failed"] == 0 for case in cases) else "failed"
        return {"status": status, "cases": cases, "commands": commands, "artifact_sha256": {p.name: bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()}}
    if args.work_dir:
        retained = str(args.work_dir.resolve())
        result = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-phase2-barostat-timing-") as d:
            result = evaluate(Path(d) / "run")
    if bonded.sha(gumol) != gh or bonded.sha(gmx) != lh or bonded.sha(actual) != expected or bonded.sha(library) != bonded.LIBRARY_SHA256 or any(bonded.sha(ROOT / p) != h for p,h in pins.items()):
        raise ValueError("source or executable changed during comparison")
    report = {"schema_version": 1, "status": result["status"], "purpose": "matched-timestamp constrained barostat timing investigation", "inputs_sha256": pins, "gumol_executable_sha256": gh, "gromacs_launcher_sha256": lh, "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": bonded.LIBRARY_SHA256, "gromacs_version": version, "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(), "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()), "environment": {"OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"}, "temporary_artifact_directory": retained, "result": result,
              "limitations": "Synthetic force-free constrained dimer; endpoint GROMACS pressure can include constraint terms absent from Gumol, and Gumol feedback time differs from endpoint. Not a validated pressure-coupling or production comparison."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        sys.exit(1)


if __name__ == "__main__":
    main()
