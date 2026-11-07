#!/usr/bin/env python3
"""Compare the declared synthetic fixture with the pinned GROMACS tools."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIXTURE = HERE / "fixtures/whole_molecule_reference.json"
PROTOCOL = HERE / "gates/20261107/whole-molecule/GROMACS_PROTOCOL.md"
ENVIRONMENT = HERE / "gates/20261105/final-push/gromacs-environment.json"
LIMITS = {"bond_vector_angstrom": 0.011, "rg_angstrom": 0.02, "rmsd_angstrom": 0.02}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gro_frame(coords, cell, time):
    lines = [f"synthetic t= {time:.3f}", str(len(coords))]
    for i, xyz in enumerate(coords, 1):
        lines.append(f"{1:5d}{'MOL':<5}{('C'+str(i)):>5}{i:5d}" + "".join(f"{x / 10:8.3f}" for x in xyz))
    lines.append("".join(f"{x / 10:10.5f}" for x in cell))
    return "\n".join(lines) + "\n"


def read_gro(path, atoms, frames):
    lines = path.read_text().splitlines()
    result, i = [], 0
    while i < len(lines):
        if i + atoms + 2 >= len(lines) or int(lines[i + 1].strip()) != atoms:
            raise ValueError("invalid GRO frame size")
        rows = lines[i + 2:i + 2 + atoms]
        if any(int(row[15:20]) != index for index, row in enumerate(rows, 1)):
            raise ValueError("GRO atom order differs from the fixture")
        result.append([[float(row[j:j + 8]) * 10 for j in (20, 28, 36)] for row in rows])
        i += atoms + 3
    values = np.asarray(result)
    if values.shape != (frames, atoms, 3) or not np.isfinite(values).all():
        raise ValueError("invalid GRO frame count or coordinates")
    return values


def read_xvg(path, frames):
    rows = [line.split() for line in path.read_text().splitlines() if line.strip() and not line.startswith(('#', '@'))]
    values = np.asarray([[float(row[0]), float(row[1]) * 10] for row in rows])
    if values.shape != (frames, 2) or not np.isfinite(values).all():
        raise ValueError("invalid XVG frame count or values")
    if not np.allclose(values[:, 0], np.arange(frames), atol=1e-8, rtol=0):
        raise ValueError("unexpected XVG frame times")
    return values[:, 1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmx", type=Path, required=True)
    args = parser.parse_args()
    gmx = args.gmx.resolve(strict=True)
    version = subprocess.check_output([str(gmx), "--version"], text=True, stderr=subprocess.STDOUT)
    executable_line = next(line for line in version.splitlines() if line.startswith("Executable:"))
    executable = Path(executable_line.split(":", 1)[1].strip()).resolve(strict=True)
    expected = json.loads(ENVIRONMENT.read_text())
    if sha256(executable) != expected["gromacs_actual_binary_sha256"] or "Precision:           double" not in version:
        raise ValueError("GROMACS executable differs from the pinned double-precision binary")
    fixture = json.loads(FIXTURE.read_text())
    masses, bonds, frames = fixture["masses"], fixture["bonds"], fixture["frames"]
    if len(frames) != 2 or len(masses) != 4:
        raise ValueError("protocol expects exactly two frames and four atoms")
    commands = []
    with tempfile.TemporaryDirectory(prefix="gumol-gmx-comparison-") as tmp:
        work = Path(tmp)
        (work / "wrapped.gro").write_text("".join(gro_frame(frame["wrapped"], fixture["cell"], t) for t, frame in enumerate(frames)))
        (work / "reference.gro").write_text(gro_frame(frames[0]["whole"], fixture["cell"], 0))
        top = "[ defaults ]\n1 2 yes 0.5 0.5\n[ atomtypes ]\nX 12.0 0.0 A 0.3 0.0\n[ moleculetype ]\nMOL 3\n[ atoms ]\n"
        top += "".join(f"{i} X 1 MOL C{i} {i} 0.0 {mass}\n" for i, mass in enumerate(masses, 1))
        top += "[ bonds ]\n" + "".join(f"{a + 1} {b + 1} 1 0.1 100\n" for a, b in bonds)
        top += "[ system ]\nsynthetic ring\n[ molecules ]\nMOL 1\n"
        (work / "fixture.top").write_text(top)
        (work / "fixture.mdp").write_text("integrator = md\nnsteps = 0\ncutoff-scheme = Verlet\nnstlist = 10\nrlist = 0.4\nrcoulomb = 0.4\nrvdw = 0.4\ncoulombtype = cutoff\nvdwtype = cutoff\npbc = xyz\nnstcomm = 0\n")

        def run(arguments, input_text=""):
            commands.append(["gmx_d", *arguments])
            result = subprocess.run([str(gmx), *arguments], input=input_text, cwd=work, capture_output=True, text=True)
            if result.returncode:
                raise RuntimeError(f"GROMACS command failed: {arguments}\n{result.stdout}\n{result.stderr}")

        run(["grompp", "-f", "fixture.mdp", "-c", "reference.gro", "-p", "fixture.top", "-o", "fixture.tpr", "-po", "mdout.mdp"])
        run(["trjconv", "-f", "wrapped.gro", "-s", "fixture.tpr", "-o", "whole.gro", "-pbc", "whole"], "0\n")
        run(["gyrate", "-f", "whole.gro", "-s", "fixture.tpr", "-o", "rg.xvg", "-xvg", "none", "-normpbc", "-sel", "all"])
        run(["rms", "-f", "whole.gro", "-s", "fixture.tpr", "-o", "rmsd.xvg", "-xvg", "none", "-nomw", "-nopbc", "-fit", "rot+trans"], "0\n0\n")
        gmx_coordinates = read_gro(work / "whole.gro", len(masses), len(frames))
        rg = read_xvg(work / "rg.xvg", len(frames))
        rmsd = read_xvg(work / "rmsd.xvg", len(frames))
        inputs = {name: sha256(work / name) for name in ("wrapped.gro", "reference.gro", "fixture.top", "fixture.mdp")}
        outputs = {name: sha256(work / name) for name in ("whole.gro", "rg.xvg", "rmsd.xvg")}
        xvg_rows = {name: (work / name).read_text().splitlines() for name in ("rg.xvg", "rmsd.xvg")}
    gumol_command = ["cargo", "run", "--quiet", "--example", "whole_molecule_reference", "--", str(FIXTURE)]
    gumol = json.loads(subprocess.check_output(gumol_command, cwd=ROOT, text=True))
    coords = np.asarray(gumol["coordinates"])
    metrics = np.asarray(gumol["rmsd_rg"])
    pairs = np.asarray(bonds)
    diff = {
        "bond_vector_angstrom": float(np.max(np.abs((gmx_coordinates[:, pairs[:, 1]] - gmx_coordinates[:, pairs[:, 0]]) - (coords[:, pairs[:, 1]] - coords[:, pairs[:, 0]])))),
        "rg_angstrom": float(np.max(np.abs(rg - metrics[:, 1]))),
        "rmsd_angstrom": float(np.max(np.abs(rmsd - metrics[:, 0]))),
    }
    passed = all(np.isfinite(value) and value <= LIMITS[name] for name, value in diff.items())
    record = {
        "schema_version": 1, "status": "passed" if passed else "failed",
        "purpose": "synthetic two-frame GROMACS whole-molecule observable comparison",
        "protocol_sha256": sha256(PROTOCOL), "fixture_sha256": sha256(FIXTURE),
        "environment_record_sha256": sha256(ENVIRONMENT), "reference_script_sha256": sha256(Path(__file__)),
        "rust_example_sha256": sha256(ROOT / "examples/whole_molecule_reference.rs"),
        "reconstruction_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/reconstruct.rs"),
        "analysis_module_sha256": sha256(ROOT / "gumol-sim/src/analysis/mod.rs"),
        "alignment_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/kabsch.rs"),
        "geometry_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/geometry.rs"),
        "gromacs_launcher_sha256": sha256(gmx), "gromacs_actual_binary_sha256": sha256(executable),
        "gromacs_version": version, "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "python_version": sys.version.split()[0], "numpy_version": np.__version__,
        "rustc_version": subprocess.check_output(["rustc", "--version"], text=True).strip(),
        "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
        "gromacs_commands": commands, "gumol_command": gumol_command,
        "input_sha256": inputs, "output_sha256": outputs,
        "interactive_group_selections": {"trjconv": [0], "rms": [0, 0]},
        "gro_coordinate_precision_nm": 0.001, "xvg_rows_as_written": xvg_rows,
        "limits": LIMITS, "maximum_absolute_differences": diff,
        "gromacs_rg_angstrom": rg.tolist(), "gromacs_rmsd_angstrom": rmsd.tolist(),
        "gumol_rmsd_rg_angstrom": metrics.tolist(),
        "limitations": "Two synthetic frames; no study system, dynamics, force-field, triclinic, multicomponent or periodic SASA validation.",
    }
    print(json.dumps(record, indent=2, allow_nan=False))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
