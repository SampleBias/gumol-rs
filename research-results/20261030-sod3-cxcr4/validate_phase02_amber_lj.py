#!/usr/bin/env python3
"""Evaluate the predeclared Amber Lennard-Jones fixture against GROMACS."""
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

ROOT = bonded.ROOT
GATE = bonded.GATE
FIXTURE = GATE / "amber-lj-fixture.json"
PROTOCOL = GATE / "AMBER_LJ_PROTOCOL.md"


def flag(name, values, kind):
    width, count = (16, 5) if kind == "E" else (8, 10) if kind == "I" else (4, 20)
    formatted = [f"{v:16.8E}" if kind == "E" else f"{v:8d}" if kind == "I" else f"{v:<4}" for v in values]
    return f"%FLAG {name}\n%FORMAT({count}{kind}{width}{'.8' if kind == 'E' else ''})\n" + "".join("".join(formatted[i:i + count]) + "\n" for i in range(0, len(formatted), count))


def amber_topology(fixture, scnb, remove_exclusion=False):
    exclusions = [2, 3, 4, 0 if remove_exclusion else 5, 3, 4, 5, 4, 5, 5, 0, 0]
    fields = [
        ("CHARGE", [0.0] * 6, "E"), ("MASS", [12.0] * 6, "E"),
        ("ATOM_TYPE_INDEX", [1] * 6, "I"), ("NONBONDED_PARM_INDEX", [1], "I"),
        ("BOND_FORCE_CONSTANT", [0.0], "E"), ("BOND_EQUIL_VALUE", [1.5], "E"),
        ("BONDS_WITHOUT_HYDROGEN", [0, 3, 1, 3, 6, 1, 6, 9, 1, 9, 12, 1], "I"),
        ("ANGLE_FORCE_CONSTANT", [0.0], "E"), ("ANGLE_EQUIL_VALUE", [1.9], "E"),
        ("ANGLES_WITHOUT_HYDROGEN", [0, 3, 6, 1, 3, 6, 9, 1, 6, 9, 12, 1], "I"),
        ("DIHEDRAL_FORCE_CONSTANT", [0.0], "E"), ("DIHEDRAL_PERIODICITY", [1.0], "E"),
        ("DIHEDRAL_PHASE", [0.0], "E"), ("DIHEDRALS_WITHOUT_HYDROGEN", [0, 3, 6, 9, 1, 3, 6, 9, 12, 1], "I"),
        ("SCEE_SCALE_FACTOR", [1.2], "E"), ("SCNB_SCALE_FACTOR", [scnb], "E"),
        ("LENNARD_JONES_ACOEF", [fixture["amber_a_kcal_angstrom12"]], "E"),
        ("LENNARD_JONES_BCOEF", [fixture["amber_b_kcal_angstrom6"]], "E"),
        ("NUMBER_EXCLUDED_ATOMS", [4, 3, 2, 1, 1, 1], "I"),
        ("EXCLUDED_ATOMS_LIST", exclusions, "I"), ("AMBER_ATOM_TYPE", ["CT"] * 6, "a"),
    ]
    return "".join(flag(*field) for field in fields)


def inpcrd(frame):
    values = [v * 10 for atom in frame for v in atom] + [40.0, 40.0, 40.0, 90.0, 90.0, 90.0]
    return "Phase 2 fixture\n     6\n" + "".join("".join(f"{v:12.7f}" for v in values[i:i + 6]) + "\n" for i in range(0, len(values), 6))


def topology(f, scnb):
    lines = ["[ defaults ]", f"1 2 yes {1 / scnb:.8f} 0.83333333", "", "[ atomtypes ]",
             f"CT 12.0 0.0 A {f['sigma_nm']} {f['epsilon_kj_mol']}", "", "[ moleculetype ]", "CHAIN 3", "", "[ atoms ]"]
    lines += [f"{i} CT 1 CHN C{i} 1 0.0 12.0" for i in range(1, 6)]
    lines += ["", "[ bonds ]"] + [f"{i} {i + 1} 1 0.15 0" for i in range(1, 5)]
    lines += ["", "[ angles ]"] + [f"{i} {i + 1} {i + 2} 1 109 0" for i in range(1, 4)]
    lines += ["", "[ dihedrals ]"] + [f"{i} {i + 1} {i + 2} {i + 3} 1 0 0 1" for i in range(1, 3)]
    lines += ["", "[ pairs ]", "1 4 1", "2 5 1", "", "[ exclusions ]", "1 5", "", "[ moleculetype ]", "FREE 0", "", "[ atoms ]", "1 CT 2 FRE C6 2 0.0 12.0", "", "[ system ]", "Neutral Amber LJ", "", "[ molecules ]", "CHAIN 1", "FREE 1", ""]
    return "\n".join(lines)


def gro(frame):
    lines = ["Phase 2 Amber LJ", "6"]
    for i, (x, y, z) in enumerate(frame):
        lines.append(f"{1 if i < 5 else 2:5d}{'CHN' if i < 5 else 'FRE':<5}{('C' + str(i + 1)):>5}{i + 1:5d}{x:8.3f}{y:8.3f}{z:8.3f}{0.0:8.4f}{0.0:8.4f}{0.0:8.4f}")
    return "\n".join(lines + ["   4.00000   4.00000   4.00000", ""])


def validate_gumol(result):
    if set(result) != {"schema_version", "pair_energy_kj_mol", "other_energy_kj_mol", "forces_kj_mol_nm"} or result["schema_version"] != 1:
        raise ValueError("unexpected Gumol output")
    forces = result["forces_kj_mol_nm"]
    if not isinstance(forces, list) or len(forces) != 6 or any(not isinstance(v, list) or len(v) != 3 for v in forces):
        raise ValueError("invalid Gumol force shape")
    values = [result["pair_energy_kj_mol"], result["other_energy_kj_mol"]] + [x for v in forces for x in v]
    if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) for v in values) or abs(result["other_energy_kj_mol"]) > 1e-10:
        raise ValueError("non-finite output or non-LJ energy")


def compare_force(g, r):
    return [{"atom": atom, "axis": axis, "gumol": g[atom][axis], "reference": r[atom][axis],
             "absolute_error": abs(g[atom][axis] - r[atom][axis]), "limit": 0.01 + 0.0001 * abs(r[atom][axis]),
             "passed": abs(g[atom][axis] - r[atom][axis]) <= 0.01 + 0.0001 * abs(r[atom][axis])}
            for atom in range(6) for axis in range(3)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    f = json.loads(FIXTURE.read_text())
    if f["schema_version"] != 1 or f["cell_nm"] != 4 or f["scnb"] != [2.0, 4.0] or len(f["frames_nm"]) != 4:
        raise ValueError("invalid fixture identity")
    for frame in f["frames_nm"]:
        if len(frame) != 6 or any(len(p) != 3 or any(not math.isfinite(v) or not 0 < v < 4 or abs(v * 1000 - round(v * 1000)) > 1e-9 for v in p) for p in frame):
            raise ValueError("invalid frame")
    env = {k: v for k, v in os.environ.items() if not k.startswith("LD_")}
    env.update(OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_hash, launcher_hash = bonded.sha(gumol), bonded.sha(gmx)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(bonded.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = actual.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if bonded.sha(actual) != expected or actual.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or bonded.sha(library) != bonded.LIBRARY_SHA256:
        raise ValueError("GROMACS executable or library is not pinned")
    deps = subprocess.check_output(["ldd", str(actual)], env=env, text=True)
    liblines = [line.strip() for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(liblines) != 1 or Path(liblines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("unexpected linked GROMACS library")
    sources = [FIXTURE, PROTOCOL, Path(__file__).resolve(), ROOT / "examples/phase2_amber_nonbonded.rs", bonded.ENVIRONMENT, ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-input/Cargo.toml", ROOT / "gumol-core/Cargo.toml", Path(bonded.__file__).resolve()]
    sources += sorted((ROOT / "gumol-input/src").rglob("*.rs")) + sorted((ROOT / "gumol-core/src").rglob("*.rs"))
    pins = {str(p.relative_to(ROOT)): bonded.sha(p) for p in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        commands, artifacts, cases = [], {}, []
        def run(command, data=None):
            command = [str(x) for x in command]
            commands.append(command)
            proc = subprocess.run(command, cwd=base, env=env, input=data, text=True, capture_output=True, timeout=60, errors="replace")
            log = base / f"command-{len(commands):03d}.log"
            log.write_text(proc.stdout + "\n" + proc.stderr)
            if proc.returncode:
                raise RuntimeError(f"command failed: {command}\n{proc.stderr[-4000:]}")
            return proc.stdout
        mdp = bonded.MDP.replace("0.8", "1.0")
        (base / "fixture.mdp").write_text(mdp)
        for scnb in f["scnb"]:
            (base / "fixture.top").write_text(topology(f, scnb))
            (base / "fixture.prmtop").write_text(amber_topology(f, scnb))
            frames = []
            for index, positions in enumerate(f["frames_nm"]):
                prefix = f"s{int(scnb)}-f{index}"
                (base / f"{prefix}.gro").write_text(gro(positions))
                (base / f"{prefix}.inpcrd").write_text(inpcrd(positions))
                (base / f"{prefix}.prmtop").write_text(amber_topology(f, scnb))
                (base / f"{prefix}.top").write_text(topology(f, scnb))
                gumol_frame = json.loads(run([gumol, f"{prefix}.prmtop", f"{prefix}.inpcrd"]))
                validate_gumol(gumol_frame)
                run([gmx, "grompp", "-f", "fixture.mdp", "-c", f"{prefix}.gro", "-p", f"{prefix}.top", "-o", f"{prefix}.tpr", "-maxwarn", "0"])
                run([gmx, "mdrun", "-s", f"{prefix}.tpr", "-deffnm", prefix, "-nt", "1", "-nb", "cpu"])
                run([gmx, "traj", "-s", f"{prefix}.tpr", "-f", f"{prefix}.trr", "-of", f"{prefix}-force.xvg", "-ox", f"{prefix}-coord.xvg", "-xvg", "none", "-fp"], "0\n")
                run([gmx, "energy", "-f", f"{prefix}.edr", "-o", f"{prefix}-energy.xvg", "-xvg", "xmgrace", "-dp"], "LJ-14\nLJ-(SR)\nPotential\n0\n")
                force = bonded.xvg_row(base / f"{prefix}-force.xvg", 19)
                coord = bonded.xvg_row(base / f"{prefix}-coord.xvg", 19)
                energy_path = base / f"{prefix}-energy.xvg"
                energy = bonded.xvg_row(energy_path, 4)
                legends = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', energy_path.read_text(), re.MULTILINE)
                if legends != [("0", "LJ-14"), ("1", "LJ (SR)"), ("2", "Potential")] or '@    yaxis  label "(kJ/mol)"' not in energy_path.read_text():
                    raise ValueError(f"unexpected GROMACS energy labels: {legends}")
                if any(x != 0 for x in (force[0], coord[0], energy[0])) or any(abs(a-b) > 1e-12 for a, b in zip(coord[1:], [v for p in positions for v in p])):
                    raise ValueError("reference frame or time mismatch")
                if abs(energy[1] + energy[2] - energy[3]) > 1e-8:
                    raise ValueError("non-LJ reference energy")
                ref = {"pair_energy_kj_mol": energy[1] + energy[2], "lj14_kj_mol": energy[1], "lj_sr_kj_mol": energy[2], "forces_kj_mol_nm": [force[1+3*i:4+3*i] for i in range(6)]}
                frames.append({"gumol": gumol_frame, "gromacs": ref, "force_checks": compare_force(gumol_frame["forces_kj_mol_nm"], ref["forces_kj_mol_nm"])})
            for frame in frames[1:]:
                g = frame["gumol"]["pair_energy_kj_mol"] - frames[0]["gumol"]["pair_energy_kj_mol"]
                r = frame["gromacs"]["pair_energy_kj_mol"] - frames[0]["gromacs"]["pair_energy_kj_mol"]
                frame["energy_change_check"] = {"gumol_delta": g, "reference_delta": r, "absolute_error": abs(g-r), "limit": 0.01 + 0.00001*abs(r), "passed": abs(g-r) <= 0.01 + 0.00001*abs(r)}
            cases.append({"scnb": scnb, "frames": frames})
        controls = {}
        for name, scnb, removed in [("wrong_scnb", 1.0, False), ("missing_exclusion", 2.0, True)]:
            (base / f"{name}.prmtop").write_text(amber_topology(f, scnb, removed))
            g = json.loads(run([gumol, f"{name}.prmtop", "s2-f0.inpcrd"]))
            validate_gumol(g)
            checks = compare_force(g["forces_kj_mol_nm"], cases[0]["frames"][0]["gromacs"]["forces_kj_mol_nm"])
            controls[name] = {"gumol": g, "force_checks": checks, "detected": any(not check["passed"] for check in checks)}
        for path in sorted(base.iterdir()):
            if path.is_file():
                artifacts[path.name] = bonded.sha(path)
        positive = all(c["passed"] for case in cases for frame in case["frames"] for c in frame["force_checks"]) and all(frame["energy_change_check"]["passed"] for case in cases for frame in case["frames"][1:])
        return {"status": "passed" if positive and all(c["detected"] for c in controls.values()) else "failed", "cases": cases, "negative_controls": controls, "commands": commands, "artifact_sha256": artifacts}

    if args.work_dir:
        result = evaluate(args.work_dir.resolve())
        retained = str(args.work_dir.resolve())
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-phase2-amber-lj-") as directory:
            result = evaluate(Path(directory) / "run")
    if bonded.sha(gumol) != gumol_hash or bonded.sha(gmx) != launcher_hash or bonded.sha(actual) != expected or bonded.sha(library) != bonded.LIBRARY_SHA256 or any(bonded.sha(ROOT / path) != digest for path, digest in pins.items()):
        raise ValueError("inputs or executables changed during comparison")
    report = {"schema_version": 1, "status": result["status"], "purpose": "synthetic neutral Amber LJ import", "input_sha256": pins, "gumol_executable_sha256": gumol_hash, "gromacs_launcher_sha256": launcher_hash, "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": bonded.LIBRARY_SHA256, "gromacs_version": version, "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(), "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()), "execution_environment": {"OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"}, "temporary_artifact_directory": retained, "result": result,
              "build_command": ["cargo", "build", "--release", "-p", "gumol", "--example", "phase2_amber_nonbonded"],
              "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_phase02_amber_lj.py", "--gumol", "target/release/examples/phase2_amber_nonbonded", "--gmx", "PATH_TO_PINNED_GMX_D"],
              "limitations": "Synthetic static neutral LJ only; no charges, PME, constraints, pressure, water, protein, membrane, GPU or dynamics."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        sys.exit(1)


if __name__ == "__main__":
    main()
