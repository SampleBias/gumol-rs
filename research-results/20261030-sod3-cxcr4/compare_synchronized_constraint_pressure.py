#!/usr/bin/env python3
"""Compare synchronized GROMACS water trajectories to a continuous diagnostic.

Runs fixed-cell, force-free, constrained three-site dynamics, then compares
each saved pressure tensor with a continuous constraint solve using the
positions and velocity-projected velocities exported at the same frame time.
This is exploratory: discrete and continuous estimators need not match, and
the test does not validate a barostat, thermostat or production force field.
"""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

import numpy as np

from constraint_virial_prototype import evaluate


ROOT = Path(__file__).parent
INPUTS = ROOT / "gates/20261105/dispersion"
PAIRS = [(0, 1), (0, 2), (1, 2)]
MASS = np.array([15.9994, 1.008, 1.008])
BOX = np.array([3.0, 3.0, 3.0])


def project_velocities(x, v):
    jac = np.zeros((3, 3, 3))
    for c, (i, j) in enumerate(PAIRS):
        r = x[i] - x[j]
        r -= BOX * np.rint(r / BOX)
        jac[c, i], jac[c, j] = r, -r
    matrix = np.einsum("cai,dai,a->cd", jac, jac, 1 / MASS)
    residual = np.einsum("cai,ai->c", jac, v)
    multipliers = np.linalg.solve(matrix, -residual)
    corrected = v + np.einsum("c,cai,a->ai", multipliers, jac, 1 / MASS)
    return corrected, float(np.max(np.abs(residual)))


def run(command, cwd, input_text=None):
    proc = subprocess.run(command, cwd=cwd, input=input_text, text=True, capture_output=True, timeout=120)
    if proc.returncode:
        raise RuntimeError(f"command failed ({proc.returncode}): {command}\n{proc.stderr[-3000:]}")
    return proc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmx", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path, help="new temporary output directory")
    parser.add_argument("--duration-ps", type=float, default=0.2,
                        help="same physical duration for both timesteps (default 0.2 ps)")
    args = parser.parse_args()
    if not np.isfinite(args.duration_ps) or args.duration_ps <= 0:
        raise ValueError("duration must be positive and finite")
    gmx = str(args.gmx.resolve())
    args.output_dir.mkdir(parents=True, exist_ok=False)
    output = args.output_dir.resolve()
    inputs = [INPUTS / f"water-constraints.{suffix}" for suffix in ("top", "gro", "mdp")]
    original_mdp = inputs[2].read_text()
    results = []
    for label, dt in (("01fs", 0.0001), ("1fs", 0.001)):
        steps = round(args.duration_ps / dt)
        if not 2 <= steps <= 10000 or not np.isclose(steps * dt, args.duration_ps, rtol=0, atol=1e-10):
            raise ValueError("duration must be a multiple of both timesteps and give 2–10000 steps per run")
        work = output / label
        work.mkdir()
        mdp, count = re.subn(r"(?m)^dt\s*=.*$", f"dt = {dt}", original_mdp)
        mdp, step_count = re.subn(r"(?m)^nsteps\s*=.*$", f"nsteps = {steps}", mdp)
        if count != 1 or step_count != 1:
            raise ValueError("expected exactly one dt and nsteps in MDP")
        (work / "input.mdp").write_text(mdp)
        prepared = run([gmx, "grompp", "-f", "input.mdp", "-c", str(inputs[1]), "-p", str(inputs[0]),
                        "-o", "run.tpr", "-po", "processed.mdp", "-maxwarn", "1"], work)
        # This diagnostic deliberately preserves center-of-mass motion; do not
        # let -maxwarn mask any different warning.
        warning_text = prepared.stdout + prepared.stderr
        if (len(re.findall(r"WARNING \d+ \[", warning_text)) != 1
                or "You are not using center of mass motion removal" not in warning_text):
            raise ValueError("unexpected GROMACS preprocessing warnings")
        run([gmx, "mdrun", "-s", "run.tpr", "-deffnm", "run", "-nt", "1"], work)
        run([gmx, "traj", "-s", "run.tpr", "-f", "run.trr", "-ox", "positions.xvg",
             "-ov", "velocities.xvg", "-xvg", "none", "-fp"], work, "0\n")
        names = "\n".join(f"Pres-{axis}" for axis in ("XX", "XY", "XZ", "YX", "YY", "YZ", "ZX", "ZY", "ZZ"))
        run([gmx, "energy", "-f", "run.edr", "-o", "pressure.xvg", "-xvg", "none", "-dp"],
            work, names + "\n0\n")
        pos = np.loadtxt(work / "positions.xvg")
        vel = np.loadtxt(work / "velocities.xvg")
        pressure = np.loadtxt(work / "pressure.xvg")
        if (pos.shape != (steps+1, 10) or vel.shape != pos.shape or pressure.shape != pos.shape
                or not np.allclose(pos[:, 0], vel[:, 0], atol=1e-8, rtol=0)
                or not np.allclose(pos[:, 0], pressure[:, 0], atol=1e-8, rtol=0)):
            raise ValueError("GROMACS frames are incomplete or time stamps differ")
        differences, radial, corrections, tensors = [], [], [], []
        for p, v, g in zip(pos, vel, pressure):
            xyz, raw_v = p[1:].reshape((3, 3)), v[1:].reshape((3, 3))
            projected, error = project_velocities(xyz, raw_v)
            state = {"positions_nm": xyz.tolist(), "velocities_nm_ps": projected.tolist(),
                     "masses_u": MASS.tolist(), "box_nm": BOX.tolist(),
                     "nonconstraint_forces_kj_mol_nm": np.zeros((3, 3)).tolist(),
                     "constraints": [list(pair) for pair in PAIRS]}
            calculated = np.asarray(evaluate(state)["kinetic_plus_constraint_pressure_tensor_bar"])
            tensors.append(calculated)
            differences.append(float(np.max(np.abs(calculated - g[1:].reshape((3, 3))))))
            radial.append(error)
            corrections.append(float(np.max(np.abs(projected - raw_v))))
        tensors = np.asarray(tensors)
        target = pressure[2:-2, 1:].reshape((-1, 3, 3))
        offsets = []
        # Exploratory only: use identical interior pressure frames for each
        # offset. This cannot by itself identify an integrator's time level.
        for shift in (-2, -1, 0, 1, 2):
            sample = tensors[2+shift:len(tensors)-2+shift]
            offsets.append({"diagnostic_frame_offset": shift,
                            "tensor_component_rms_difference_bar": float(np.sqrt(np.mean((sample-target)**2)))})
        results.append({"dt_fs": dt*1000, "frames": len(pos), "duration_ps": float(pos[-1, 0]),
                        "initial_tensor_max_difference_bar": differences[0],
                        "final_tensor_max_difference_bar": differences[-1],
                        "largest_frame_tensor_difference_bar": max(differences),
                        "max_unprojected_radial_velocity_nm2_ps": max(radial),
                        "max_velocity_projection_component_nm_ps": max(corrections),
                        "exploratory_frame_offsets": offsets})
    version = run([gmx, "--version"], output).stdout
    executable = re.search(r"(?m)^Executable:\s*(.+)$", version)
    if not executable or not Path(executable[1].strip()).is_file():
        raise ValueError("cannot identify the executed GROMACS binary")
    actual_binary = Path(executable[1].strip())
    record = {"scope": "Synchronized fixed-cell force-free water pressure diagnostic; not production validation",
              "version_output": version, "gromacs_launcher_sha256": hashlib.sha256(Path(gmx).read_bytes()).hexdigest(),
              "gromacs_actual_binary_sha256": hashlib.sha256(actual_binary.read_bytes()).hexdigest(),
              "inputs_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
              "method": "project exported velocities, evaluate continuous constraint virial and kinetic tensor",
              "limitations": "discrete pressure time convention unverified; no external forces, thermostat or barostat",
              "results": results}
    (output / "summary.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
