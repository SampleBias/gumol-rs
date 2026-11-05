#!/usr/bin/env python3
"""Run the prespecified forced-SETTLE initial-frame pressure diagnostic.

This synthetic four-atom system is not a water force field or a production
validation. The complete protocol and tolerances were recorded in
gates/20261105/dispersion/SETTLE_FORCE_PROTOCOL.md before evaluation.
"""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

import numpy as np

from constraint_virial_prototype import KJ_MOL_NM3_TO_BAR, evaluate


ROOT = Path(__file__).parent
INPUTS = ROOT / "gates/20261105/dispersion"
BOX = np.array([3.0, 3.0, 3.0])
MASSES = [15.9994, 1.008, 1.008, 12.0]
CONSTRAINTS = [[0, 1], [0, 2], [1, 2]]
LIMITS = {"energy_difference_kj_mol": 1e-6,
          "max_force_component_difference_kj_mol_nm": 1e-5,
          "max_pressure_component_difference_bar": 2e-5}


def lj_terms(positions):
    """Return independently calculated O–X LJ energy, force and virial."""
    r = positions[0] - positions[3]
    r -= BOX * np.rint(r / BOX)
    r2 = float(np.dot(r, r))
    if not np.isfinite(r2) or r2 <= 0:
        raise ValueError("invalid O–X separation")
    sigma, epsilon = 0.30, 0.40
    s6 = (sigma * sigma / r2)**3
    energy = 4 * epsilon * (s6*s6 - s6)
    pair_force = 24 * epsilon * (2*s6*s6 - s6) * r / r2
    forces = np.zeros((4, 3))
    forces[0], forces[3] = pair_force, -pair_force
    return energy, forces, np.outer(r, pair_force)


def run(command, cwd, input_text=None):
    result = subprocess.run(command, cwd=cwd, input=input_text, text=True, capture_output=True, timeout=120)
    if result.returncode:
        raise RuntimeError(f"command failed ({result.returncode}): {command}\n{result.stderr[-3000:]}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmx", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path, help="new temporary output directory")
    args = parser.parse_args()
    gmx = str(args.gmx.resolve())
    args.output_dir.mkdir(parents=True, exist_ok=False)
    output = args.output_dir.resolve()
    files = [INPUTS / f"settle-lj.{ext}" for ext in ("top", "gro", "mdp")]
    run([gmx, "grompp", "-f", str(files[2]), "-c", str(files[1]), "-p", str(files[0]),
         "-o", "run.tpr", "-po", "processed.mdp"], output)
    run([gmx, "mdrun", "-s", "run.tpr", "-deffnm", "run", "-nt", "1"], output)
    if not re.search(r"(?m)^\s*Settle\s+\d", (output / "run.log").read_text()):
        raise ValueError("GROMACS log does not show a SETTLE calculation")
    run([gmx, "traj", "-s", "run.tpr", "-f", "run.trr", "-ox", "pos.xvg", "-ov", "vel.xvg",
         "-of", "force.xvg", "-xvg", "none", "-fp"], output, "0\n")
    names = ["LJ-(SR)"] + [f"Pres-{axis}" for axis in ("XX", "XY", "XZ", "YX", "YY", "YZ", "ZX", "ZY", "ZZ")]
    run([gmx, "energy", "-f", "run.edr", "-o", "energy.xvg", "-xvg", "none", "-dp"],
        output, "\n".join(names) + "\n0\n")
    pos, vel, force = (np.loadtxt(output / name) for name in ("pos.xvg", "vel.xvg", "force.xvg"))
    energy = np.loadtxt(output / "energy.xvg")
    if (pos.shape != (2, 13) or vel.shape != pos.shape or force.shape != pos.shape
            or energy.shape != (2, 11) or any(abs(a[0, 0]) > 1e-12 for a in (pos, vel, force, energy))):
        raise ValueError("missing or misaligned initial-frame data")
    xyz, velocity, actual_force = (a[0, 1:].reshape((4, 3)) for a in (pos, vel, force))
    lj_energy, analytic_force, lj_virial = lj_terms(xyz)
    state = {"positions_nm": xyz.tolist(), "velocities_nm_ps": velocity.tolist(), "masses_u": MASSES,
             "nonconstraint_forces_kj_mol_nm": analytic_force.tolist(), "box_nm": BOX.tolist(),
             "constraints": CONSTRAINTS}
    diagnostic = evaluate(state)
    tensor = (np.asarray(diagnostic["kinetic_plus_constraint_pressure_tensor_bar"])
              + lj_virial / np.prod(BOX) * KJ_MOL_NM3_TO_BAR)
    gmx_tensor = energy[0, 2:].reshape((3, 3))
    differences = {"energy_difference_kj_mol": abs(float(energy[0, 1] - lj_energy)),
                   "max_force_component_difference_kj_mol_nm": float(np.max(np.abs(actual_force - analytic_force))),
                   "max_pressure_component_difference_bar": float(np.max(np.abs(gmx_tensor - tensor)))}
    # Exploratory final frame: recorded separately and not counted as meeting
    # the prospective initial-frame limits. Do not project exported velocities.
    if not all(abs(a[1, 0] - pos[1, 0]) < 1e-8 for a in (vel, force, energy)):
        raise ValueError("final-frame timestamps do not match")
    final_xyz, final_v, final_force = (a[1, 1:].reshape((4, 3)) for a in (pos, vel, force))
    final_energy, final_expected_force, final_virial = lj_terms(final_xyz)
    final_state = {"positions_nm": final_xyz.tolist(), "velocities_nm_ps": final_v.tolist(),
                   "masses_u": MASSES, "nonconstraint_forces_kj_mol_nm": final_expected_force.tolist(),
                   "box_nm": BOX.tolist(), "constraints": CONSTRAINTS}
    final = {"time_ps": float(pos[1, 0]),
             "positions_nm": final_xyz.tolist(), "velocities_nm_ps": final_v.tolist(),
             "physical_forces_kj_mol_nm": final_force.tolist(),
             "energy_difference_kj_mol": abs(float(energy[1, 1] - final_energy)),
             "max_force_component_difference_kj_mol_nm": float(np.max(np.abs(final_force-final_expected_force)))}
    try:
        final_diagnostic = evaluate(final_state)
    except ValueError as error:
        final["continuous_diagnostic_rejection"] = str(error)
    else:
        final_tensor = (np.asarray(final_diagnostic["kinetic_plus_constraint_pressure_tensor_bar"])
                        + final_virial / np.prod(BOX) * KJ_MOL_NM3_TO_BAR)
        final["max_radial_velocity_nm2_ps"] = final_diagnostic["max_radial_velocity_nm2_ps"]
        final["max_pressure_component_difference_bar"] = float(
            np.max(np.abs(energy[1, 2:].reshape((3, 3)) - final_tensor)))
    version = run([gmx, "--version"], output).stdout
    match = re.search(r"(?m)^Executable:\s*(.+)$", version)
    if not match or not Path(match[1].strip()).is_file():
        raise ValueError("cannot identify the GROMACS executable")
    record = {"scope": "Synthetic force-driven SETTLE initial frame; not production validation",
              "protocol_sha256": hashlib.sha256((INPUTS / "SETTLE_FORCE_PROTOCOL.md").read_bytes()).hexdigest(),
              "inputs_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
              "gromacs_actual_binary_sha256": hashlib.sha256(Path(match[1].strip()).read_bytes()).hexdigest(),
              "gromacs_version_output": version, "gromacs_settle_detected": True,
              "input": state, "lj_energy_kj_mol": lj_energy, "lj_virial_kj_mol": lj_virial.tolist(),
              "gromacs_physical_forces_kj_mol_nm": actual_force.tolist(),
              "gromacs_lj_energy_kj_mol": float(energy[0, 1]),
              "diagnostic_pressure_tensor_bar": tensor.tolist(), "gromacs_pressure_tensor_bar": gmx_tensor.tolist(),
              "continuous_diagnostic": diagnostic, "differences": differences, "prespecified_limits": LIMITS,
              "all_investigation_triggers_met": all(differences[k] <= LIMITS[k] for k in LIMITS),
              "exploratory_final_frame": final,
              "limitations": "one initial frame; no real water force field, thermostat, long-range electrostatics or barostat"}
    (output / "summary.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"scope": record["scope"], "differences": differences,
                      "prespecified_limits": LIMITS,
                      "all_investigation_triggers_met": record["all_investigation_triggers_met"]}, indent=2))
    if not record["all_investigation_triggers_met"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
