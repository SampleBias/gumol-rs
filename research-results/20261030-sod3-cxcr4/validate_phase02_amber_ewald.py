#!/usr/bin/env python3
"""Compare a locked Amber charge-conversion/Ewald fixture with GROMACS."""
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
from validate_phase02_amber_lj import flag

ROOT, GATE = bonded.ROOT, bonded.GATE
FIXTURE = GATE / "amber-ewald-fixture.json"
PROTOCOL = GATE / "AMBER_EWALD_PROTOCOL.md"


def amber_topology(scale=1.0):
    fields = [("CHARGE", [18.2223 * scale, -18.2223 * scale], "E"), ("MASS", [12.0, 12.0], "E"),
              ("ATOM_TYPE_INDEX", [1, 1], "I"), ("NONBONDED_PARM_INDEX", [1], "I"),
              ("LENNARD_JONES_ACOEF", [0.0], "E"), ("LENNARD_JONES_BCOEF", [0.0], "E"),
              ("AMBER_ATOM_TYPE", ["CT", "CT"], "a")]
    return "".join(flag(*field) for field in fields)


def inpcrd(frame):
    # With two atoms, a six-value trailer is ambiguous with velocities.
    # Include the explicit zero velocities before the six box values.
    values = [v * 10 for atom in frame for v in atom] + [0.0] * 6 + [40.0, 40.0, 40.0, 90.0, 90.0, 90.0]
    return "Phase 2 charged fixture\n     2\n" + "".join("".join(f"{v:12.7f}" for v in values[i:i + 6]) + "\n" for i in range(0, len(values), 6))


def gro(frame):
    lines = ["Phase 2 Amber Ewald", "2"]
    for i, (x, y, z) in enumerate(frame):
        lines.append(f"{i + 1:5d}{'ION':<5}{('C' + str(i + 1)):>5}{i + 1:5d}{x:8.3f}{y:8.3f}{z:8.3f}{0.0:8.4f}{0.0:8.4f}{0.0:8.4f}")
    return "\n".join(lines + ["   4.00000   4.00000   4.00000", ""])


TOP = """[ defaults ]
1 2 no 1.0 1.0
[ atomtypes ]
CT 12.0 0.0 A 0.3 0.0
[ moleculetype ]
POS 0
[ atoms ]
1 CT 1 ION C1 1 1.0 12.0
[ moleculetype ]
NEG 0
[ atoms ]
1 CT 2 ION C2 2 -1.0 12.0
[ system ]
Phase 2 charged fixture
[ molecules ]
POS 1
NEG 1
"""


def validate_gumol(value):
    if set(value) != {"schema_version", "coulomb_energy_kj_mol", "other_energy_kj_mol", "forces_kj_mol_nm"} or value["schema_version"] != 1:
        raise ValueError("invalid Gumol result identity")
    forces = value["forces_kj_mol_nm"]
    if not isinstance(forces, list) or len(forces) != 2 or any(not isinstance(f, list) or len(f) != 3 for f in forces):
        raise ValueError("invalid force shape")
    vals = [value["coulomb_energy_kj_mol"], value["other_energy_kj_mol"]] + [v for f in forces for v in f]
    if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) for v in vals) or abs(value["other_energy_kj_mol"]) > 1e-10:
        raise ValueError("non-finite result or unexpected non-Coulomb energy")


def force_checks(g, r):
    return [{"atom": i, "axis": a, "gumol": g[i][a], "reference": r[i][a], "absolute_error": abs(g[i][a]-r[i][a]),
             "limit": 0.01+0.0001*abs(r[i][a]), "passed": abs(g[i][a]-r[i][a]) <= 0.01+0.0001*abs(r[i][a])}
            for i in range(2) for a in range(3)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    fixture = json.loads(FIXTURE.read_text())
    if fixture["schema_version"] != 1 or fixture["cell_nm"] != 4.0 or fixture["charges_e"] != [1.0, -1.0] or len(fixture["frames_nm"]) != 4:
        raise ValueError("invalid fixture identity")
    for frame in fixture["frames_nm"]:
        if len(frame) != 2 or any(len(p) != 3 or any(not math.isfinite(v) or not 0 < v < 4 or abs(v*1000 - round(v*1000)) > 1e-9 for v in p) for p in frame):
            raise ValueError("invalid coordinates")
    env = {k: v for k, v in os.environ.items() if not k.startswith("LD_")}
    env.update(OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_hash, launcher_hash = bonded.sha(gumol), bonded.sha(gmx)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(bonded.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = actual.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if bonded.sha(actual) != expected or actual.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or bonded.sha(library) != bonded.LIBRARY_SHA256:
        raise ValueError("unexpected GROMACS binary or library")
    deps = subprocess.check_output(["ldd", str(actual)], env=env, text=True)
    lines = [line.strip() for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(lines) != 1 or Path(lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("unexpected GROMACS library resolution")
    sources = [FIXTURE, PROTOCOL, Path(__file__).resolve(), ROOT / "examples/phase2_amber_ewald.rs", bonded.ENVIRONMENT, ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-input/Cargo.toml", ROOT / "gumol-core/Cargo.toml", Path(bonded.__file__).resolve(), ROOT / "research-results/20261030-sod3-cxcr4/validate_phase02_amber_lj.py"]
    sources += sorted((ROOT / "gumol-core/src").rglob("*.rs")) + sorted((ROOT / "gumol-input/src").rglob("*.rs"))
    pins = {str(p.relative_to(ROOT)): bonded.sha(p) for p in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        commands, frames = [], []
        def run(command, data=None):
            command = [str(x) for x in command]
            commands.append(command)
            p = subprocess.run(command, cwd=base, env=env, input=data, text=True, capture_output=True, timeout=120, errors="replace")
            (base / f"command-{len(commands):03d}.log").write_text(p.stdout + "\n" + p.stderr)
            if p.returncode:
                raise RuntimeError(f"command failed: {command}\n{p.stderr[-4000:]}")
            return p.stdout
        (base / "fixture.mdp").write_text(bonded.MDP.replace("0.8", "1.0").replace("coulombtype = Cut-off", "coulombtype = Ewald") + "ewald-rtol = 1e-8\newald-geometry = 3d\nfourier-nx = 80\nfourier-ny = 80\nfourier-nz = 80\n")
        (base / "fixture.top").write_text(TOP)
        (base / "fixture.prmtop").write_text(amber_topology())
        for index, positions in enumerate(fixture["frames_nm"]):
            prefix = f"frame-{index}"
            (base / f"{prefix}.gro").write_text(gro(positions))
            (base / f"{prefix}.inpcrd").write_text(inpcrd(positions))
            g = json.loads(run([gumol, "fixture.prmtop", f"{prefix}.inpcrd"]))
            validate_gumol(g)
            run([gmx, "grompp", "-f", "fixture.mdp", "-c", f"{prefix}.gro", "-p", "fixture.top", "-o", f"{prefix}.tpr", "-maxwarn", "0"])
            run([gmx, "mdrun", "-s", f"{prefix}.tpr", "-deffnm", prefix, "-nt", "1", "-nb", "cpu"])
            run([gmx, "traj", "-s", f"{prefix}.tpr", "-f", f"{prefix}.trr", "-of", f"{prefix}-force.xvg", "-ox", f"{prefix}-coord.xvg", "-xvg", "none", "-fp"], "0\n")
            run([gmx, "energy", "-f", f"{prefix}.edr", "-o", f"{prefix}-energy.xvg", "-xvg", "xmgrace", "-dp"], "Potential\n0\n")
            force = bonded.xvg_row(base / f"{prefix}-force.xvg", 7)
            coords = bonded.xvg_row(base / f"{prefix}-coord.xvg", 7)
            energy_path = base / f"{prefix}-energy.xvg"
            energy = bonded.xvg_row(energy_path, 2)
            legends = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', energy_path.read_text(), re.MULTILINE)
            if legends != [("0", "Potential")] or '@    yaxis  label "(kJ/mol)"' not in energy_path.read_text():
                raise ValueError(f"unexpected energy labels {legends}")
            if any(v != 0 for v in (force[0], coords[0], energy[0])) or any(abs(a-b) > 1e-12 for a,b in zip(coords[1:], [v for p in positions for v in p])):
                raise ValueError("reference coordinate or time mismatch")
            ref = {"potential_energy_kj_mol": energy[1], "forces_kj_mol_nm": [force[1:4], force[4:7]]}
            frames.append({"gumol": g, "gromacs": ref, "force_checks": force_checks(g["forces_kj_mol_nm"], ref["forces_kj_mol_nm"])})
        for frame in frames[1:]:
            g = frame["gumol"]["coulomb_energy_kj_mol"] - frames[0]["gumol"]["coulomb_energy_kj_mol"]
            r = frame["gromacs"]["potential_energy_kj_mol"] - frames[0]["gromacs"]["potential_energy_kj_mol"]
            frame["energy_change_check"] = {"gumol_delta": g, "reference_delta": r, "absolute_error": abs(g-r), "limit": 0.01+0.00001*abs(r), "passed": abs(g-r) <= 0.01+0.00001*abs(r)}
        (base / "half-charge.prmtop").write_text(amber_topology(0.5))
        negative = json.loads(run([gumol, "half-charge.prmtop", "frame-0.inpcrd"]))
        validate_gumol(negative)
        checks = force_checks(negative["forces_kj_mol_nm"], frames[0]["gromacs"]["forces_kj_mol_nm"])
        control = {"gumol": negative, "force_checks": checks, "detected": any(not c["passed"] for c in checks)}
        passed = all(c["passed"] for f in frames for c in f["force_checks"]) and all(f["energy_change_check"]["passed"] for f in frames[1:]) and control["detected"]
        artifacts = {p.name: bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()}
        return {"status": "passed" if passed else "failed", "frames": frames, "negative_control": control, "commands": commands, "artifact_sha256": artifacts}

    if args.work_dir:
        retained = str(args.work_dir.resolve())
        result = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-phase2-ewald-") as d:
            result = evaluate(Path(d) / "run")
    if bonded.sha(gumol) != gumol_hash or bonded.sha(gmx) != launcher_hash or bonded.sha(actual) != expected or bonded.sha(library) != bonded.LIBRARY_SHA256 or any(bonded.sha(ROOT / p) != h for p,h in pins.items()):
        raise ValueError("sources or binaries changed during the test")
    report = {"schema_version": 1, "status": result["status"], "purpose": "synthetic neutral charged Amber direct Ewald reference", "input_sha256": pins, "gumol_executable_sha256": gumol_hash, "gromacs_launcher_sha256": launcher_hash, "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": bonded.LIBRARY_SHA256, "gromacs_version": version, "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(), "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()), "execution_environment": {"OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"}, "temporary_artifact_directory": retained, "result": result, "build_command": ["cargo", "build", "--release", "-p", "gumol", "--example", "phase2_amber_ewald"], "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_phase02_amber_ewald.py", "--gumol", "target/release/examples/phase2_amber_ewald", "--gmx", "PATH_TO_PINNED_GMX_D"], "limitations": "Two charged particles only, static direct Ewald; no PME, 1-4 scaling, exclusions, real systems, constraints, pressure, GPU or dynamics."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        sys.exit(1)


if __name__ == "__main__":
    main()
