#!/usr/bin/env python3
"""Explore forced-SETTLE pressure over synchronized frames and timesteps.

This extends the synthetic initial-frame probe. It has no prespecified
production acceptance limits and is not a validated membrane or barostat.
Unprojected exported velocities are used; a frame is rejected if the continuous
diagnostic finds its constraints inconsistent.
"""

import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np

from constraint_virial_prototype import KJ_MOL_NM3_TO_BAR, evaluate
from validate_settle_lj_reference import BOX, CONSTRAINTS, INPUTS, MASSES, lj_terms, run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmx", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--duration-ps", type=float, default=0.2)
    args = parser.parse_args()
    if not np.isfinite(args.duration_ps) or args.duration_ps <= 0:
        raise ValueError("duration must be positive and finite")
    gmx = str(args.gmx.resolve())
    args.output_dir.mkdir(parents=True, exist_ok=False)
    out = args.output_dir.resolve()
    files = [INPUTS / f"settle-lj.{ext}" for ext in ("top", "gro", "mdp")]
    original = files[2].read_text()
    results = []
    for label, dt in (("01fs", 0.0001), ("1fs", 0.001), ("2fs", 0.002)):
        steps = round(args.duration_ps / dt)
        if not 2 <= steps <= 10000 or not np.isclose(steps*dt, args.duration_ps, rtol=0, atol=1e-10):
            raise ValueError("duration must fit each timestep and yield 2–10000 steps")
        work = out / label
        work.mkdir()
        mdp, dt_count = re.subn(r"(?m)^dt\s*=.*$", f"dt = {dt}", original)
        mdp, step_count = re.subn(r"(?m)^nsteps\s*=.*$", f"nsteps = {steps}", mdp)
        if dt_count != 1 or step_count != 1:
            raise ValueError("expected exactly one dt and nsteps")
        (work / "input.mdp").write_text(mdp)
        prepared = run([gmx, "grompp", "-f", "input.mdp", "-c", str(files[1]), "-p", str(files[0]),
                        "-o", "run.tpr", "-po", "processed.mdp", "-maxwarn", "1"], work)
        warning_text = prepared.stdout + prepared.stderr
        warnings = re.findall(r"WARNING \d+ \[", warning_text)
        if len(warnings) > 1 or (warnings and "You are not using center of mass motion removal" not in warning_text):
            raise ValueError("unexpected GROMACS preprocessing warning")
        run([gmx, "mdrun", "-s", "run.tpr", "-deffnm", "run", "-nt", "1"], work)
        if not re.search(r"(?m)^\s*Settle\s+\d", (work / "run.log").read_text()):
            raise ValueError("GROMACS log does not show SETTLE")
        run([gmx, "traj", "-s", "run.tpr", "-f", "run.trr", "-ox", "pos.xvg", "-ov", "vel.xvg",
             "-of", "force.xvg", "-xvg", "none", "-fp"], work, "0\n")
        names = ["LJ-(SR)"] + [f"Pres-{axis}" for axis in ("XX", "XY", "XZ", "YX", "YY", "YZ", "ZX", "ZY", "ZZ")]
        run([gmx, "energy", "-f", "run.edr", "-o", "energy.xvg", "-xvg", "none", "-dp"],
            work, "\n".join(names) + "\n0\n")
        pos, vel, force = (np.loadtxt(work / name) for name in ("pos.xvg", "vel.xvg", "force.xvg"))
        energy = np.loadtxt(work / "energy.xvg")
        if (pos.shape != (steps+1, 13) or vel.shape != pos.shape or force.shape != pos.shape
                or energy.shape != (steps+1, 11)
                or any(not np.allclose(a[:, 0], pos[:, 0], rtol=0, atol=1e-8) for a in (vel, force, energy))):
            raise ValueError("missing or misaligned GROMACS frames")
        pressure_differences, force_differences, energy_differences, radials = [], [], [], []
        rejections = {}
        for p, v, f, e in zip(pos, vel, force, energy):
            xyz, velocity, actual_force = (a[1:].reshape((4, 3)) for a in (p, v, f))
            lj_energy, expected_force, virial = lj_terms(xyz)
            force_differences.append(float(np.max(np.abs(actual_force - expected_force))))
            energy_differences.append(abs(float(e[1] - lj_energy)))
            state = {"positions_nm": xyz.tolist(), "velocities_nm_ps": velocity.tolist(), "masses_u": MASSES,
                     "nonconstraint_forces_kj_mol_nm": expected_force.tolist(), "box_nm": BOX.tolist(),
                     "constraints": CONSTRAINTS}
            try:
                diagnostic = evaluate(state)
            except ValueError as error:
                reason = str(error)
                rejections[reason] = rejections.get(reason, 0) + 1
                continue
            tensor = (np.asarray(diagnostic["kinetic_plus_constraint_pressure_tensor_bar"])
                      + virial / np.prod(BOX) * KJ_MOL_NM3_TO_BAR)
            pressure_differences.append(float(np.max(np.abs(e[2:].reshape((3, 3)) - tensor))))
            radials.append(diagnostic["max_radial_velocity_nm2_ps"])
        results.append({"dt_fs": dt*1000, "duration_ps": float(pos[-1, 0]), "frames": len(pos),
                        "continuous_diagnostic_accepted_frames": len(pressure_differences),
                        "continuous_diagnostic_rejections": rejections,
                        "max_pressure_component_difference_bar": max(pressure_differences, default=None),
                        "initial_pressure_component_difference_bar": pressure_differences[0]
                        if len(pressure_differences) == len(pos) else None,
                        "max_radial_velocity_nm2_ps": max(radials, default=None),
                        "max_physical_force_component_difference_kj_mol_nm": max(force_differences),
                        "max_lj_energy_difference_kj_mol": max(energy_differences)})
    version = run([gmx, "--version"], out).stdout
    match = re.search(r"(?m)^Executable:\s*(.+)$", version)
    if not match or not Path(match[1].strip()).is_file():
        raise ValueError("cannot identify GROMACS executable")
    record = {"scope": "Exploratory synthetic forced-SETTLE timestep study; not production validation",
              "inputs_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
              "gromacs_actual_binary_sha256": hashlib.sha256(Path(match[1].strip()).read_bytes()).hexdigest(),
              "gromacs_version_output": version, "results": results,
              "limitations": "No prespecified pass threshold; synthetic nonbonded force, fixed box, no thermostat, barostat or electrostatics."}
    (out / "summary.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"scope": record["scope"], "results": results}, indent=2))


if __name__ == "__main__":
    main()
