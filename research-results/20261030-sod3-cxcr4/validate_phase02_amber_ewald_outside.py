#!/usr/bin/env python3
"""Compare locked Amber Ewald exclusions and 1–4 scaling with GROMACS."""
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
import validate_phase02_amber_lj as lj
import validate_phase02_amber_ewald as ewald

ROOT, GATE = bonded.ROOT, bonded.GATE
FIXTURE = GATE / "amber-ewald-pairs-outside-fixture.json"
PROTOCOL = GATE / "AMBER_EWALD_OUTSIDE_PROTOCOL.md"


def replace_once(text, before, after):
    if text.count(before) != 1:
        raise ValueError("unexpected topology template")
    return text.replace(before, after)


def amber_topology(charges, scee, remove_exclusion=False):
    topology = lj.amber_topology({"amber_a_kcal_angstrom12": 0.0, "amber_b_kcal_angstrom6": 0.0}, 2.0, remove_exclusion)
    topology = replace_once(topology, lj.flag("CHARGE", [0.0] * 6, "E"), lj.flag("CHARGE", [v * 18.2223 for v in charges], "E"))
    return replace_once(topology, lj.flag("SCEE_SCALE_FACTOR", [1.2], "E"), lj.flag("SCEE_SCALE_FACTOR", [scee], "E"))


def gromacs_topology(charges, scee):
    topology = lj.topology({"sigma_nm": 0.3, "epsilon_kj_mol": 0.0}, 2.0)
    topology = replace_once(topology, "1 2 yes 0.50000000 0.83333333", f"1 2 yes 0.5 {1/scee:.16f}")
    for i in range(5):
        topology = replace_once(topology, f"{i+1} CT 1 CHN C{i+1} 1 0.0 12.0", f"{i+1} CT 1 CHN C{i+1} 1 {charges[i]:.8f} 12.0")
    return replace_once(topology, "1 CT 2 FRE C6 2 0.0 12.0", f"1 CT 2 FRE C6 2 {charges[5]:.8f} 12.0")


def validate_gumol(value):
    if set(value) != {"schema_version", "coulomb_energy_kj_mol", "other_energy_kj_mol", "forces_kj_mol_nm"} or value["schema_version"] != 1:
        raise ValueError("invalid Gumol result")
    forces = value["forces_kj_mol_nm"]
    if not isinstance(forces, list) or len(forces) != 6 or any(not isinstance(f, list) or len(f) != 3 for f in forces):
        raise ValueError("invalid force shape")
    vals = [value["coulomb_energy_kj_mol"], value["other_energy_kj_mol"]] + [v for f in forces for v in f]
    if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) for v in vals) or abs(value["other_energy_kj_mol"]) > 1e-10:
        raise ValueError("non-finite result or non-Coulomb energy")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    f = json.loads(FIXTURE.read_text())
    if f["schema_version"] != 1 or f["cell_nm"] != 4.0 or f["charges_e"] != [0.4, -0.3, 0.2, -0.4, 0.3, -0.2] or f["scee"] != [1.2, 2.0] or len(f["frames_nm"]) != 4:
        raise ValueError("invalid fixture identity")
    for frame in f["frames_nm"]:
        if len(frame) != 6 or any(len(p) != 3 or any(not math.isfinite(v) or not 0 < v < 4 or abs(v*1000-round(v*1000)) > 1e-9 for v in p) for p in frame):
            raise ValueError("invalid coordinates")
    env = {k: v for k, v in os.environ.items() if not k.startswith("LD_")}
    env.update(OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gh, lh = bonded.sha(gumol), bonded.sha(gmx)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(bonded.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = actual.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if bonded.sha(actual) != expected or actual.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or bonded.sha(library) != bonded.LIBRARY_SHA256:
        raise ValueError("unexpected reference binary or library")
    deps = subprocess.check_output(["ldd", str(actual)], env=env, text=True)
    lines = [line.strip() for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(lines) != 1 or Path(lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("unexpected reference library resolution")
    sources = [FIXTURE, PROTOCOL, Path(__file__).resolve(), Path(bonded.__file__).resolve(), Path(lj.__file__).resolve(), Path(ewald.__file__).resolve(), ROOT / "examples/phase2_amber_ewald.rs", bonded.ENVIRONMENT, ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-input/Cargo.toml", ROOT / "gumol-core/Cargo.toml"]
    sources += sorted((ROOT / "gumol-core/src").rglob("*.rs")) + sorted((ROOT / "gumol-input/src").rglob("*.rs"))
    pins = {str(p.relative_to(ROOT)): bonded.sha(p) for p in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        commands, cases = [], []
        def run(command, data=None):
            command = [str(x) for x in command]
            commands.append(command)
            p = subprocess.run(command, cwd=base, env=env, input=data, text=True, capture_output=True, timeout=120, errors="replace")
            (base / f"command-{len(commands):03d}.log").write_text(p.stdout + "\n" + p.stderr)
            if p.returncode:
                raise RuntimeError(f"command failed: {command}\n{p.stderr[-4000:]}")
            return p.stdout
        (base / "fixture.mdp").write_text(bonded.MDP.replace("0.8", "1.0").replace("coulombtype = Cut-off", "coulombtype = Ewald") + "ewald-rtol = 1e-8\newald-geometry = 3d\nfourier-nx = 80\nfourier-ny = 80\nfourier-nz = 80\n")
        for case_index, scee in enumerate(f["scee"]):
            frames = []
            for index, positions in enumerate(f["frames_nm"]):
                prefix = f"s{case_index}-f{index}"
                (base / f"{prefix}.prmtop").write_text(amber_topology(f["charges_e"], scee))
                (base / f"{prefix}.top").write_text(gromacs_topology(f["charges_e"], scee))
                (base / f"{prefix}.gro").write_text(lj.gro(positions))
                (base / f"{prefix}.inpcrd").write_text(lj.inpcrd(positions))
                g = json.loads(run([gumol, f"{prefix}.prmtop", f"{prefix}.inpcrd"]))
                validate_gumol(g)
                run([gmx, "grompp", "-f", "fixture.mdp", "-c", f"{prefix}.gro", "-p", f"{prefix}.top", "-o", f"{prefix}.tpr", "-maxwarn", "0"])
                run([gmx, "mdrun", "-s", f"{prefix}.tpr", "-deffnm", prefix, "-nt", "1", "-nb", "cpu"])
                run([gmx, "traj", "-s", f"{prefix}.tpr", "-f", f"{prefix}.trr", "-of", f"{prefix}-force.xvg", "-ox", f"{prefix}-coord.xvg", "-xvg", "none", "-fp"], "0\n")
                run([gmx, "energy", "-f", f"{prefix}.edr", "-o", f"{prefix}-energy.xvg", "-xvg", "xmgrace", "-dp"], "Potential\n0\n")
                force = bonded.xvg_row(base / f"{prefix}-force.xvg", 19)
                coords = bonded.xvg_row(base / f"{prefix}-coord.xvg", 19)
                energy_path = base / f"{prefix}-energy.xvg"
                energy = bonded.xvg_row(energy_path, 2)
                legends = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', energy_path.read_text(), re.MULTILINE)
                if legends != [("0", "Potential")] or '@    yaxis  label "(kJ/mol)"' not in energy_path.read_text():
                    raise ValueError(f"unexpected energy labels {legends}")
                if any(v != 0 for v in (force[0], coords[0], energy[0])) or any(abs(a-b) > 1e-12 for a,b in zip(coords[1:], [v for p in positions for v in p])):
                    raise ValueError("reference coordinate or time mismatch")
                ref = {"potential_energy_kj_mol": energy[1], "forces_kj_mol_nm": [force[1+3*i:4+3*i] for i in range(6)]}
                frames.append({"gumol": g, "gromacs": ref, "force_checks": lj.compare_force(g["forces_kj_mol_nm"], ref["forces_kj_mol_nm"])})
            for frame in frames[1:]:
                g = frame["gumol"]["coulomb_energy_kj_mol"] - frames[0]["gumol"]["coulomb_energy_kj_mol"]
                r = frame["gromacs"]["potential_energy_kj_mol"] - frames[0]["gromacs"]["potential_energy_kj_mol"]
                frame["energy_change_check"] = {"gumol_delta": g, "reference_delta": r, "absolute_error": abs(g-r), "limit": 0.01+0.00001*abs(r), "passed": abs(g-r) <= 0.01+0.00001*abs(r)}
            cases.append({"scee": scee, "frames": frames})
        controls = {}
        for name, scee, removed in [("wrong_scee", 1.0, False), ("missing_exclusion", 1.2, True)]:
            (base / f"{name}.prmtop").write_text(amber_topology(f["charges_e"], scee, removed))
            g = json.loads(run([gumol, f"{name}.prmtop", "s0-f0.inpcrd"]))
            validate_gumol(g)
            checks = lj.compare_force(g["forces_kj_mol_nm"], cases[0]["frames"][0]["gromacs"]["forces_kj_mol_nm"])
            controls[name] = {"gumol": g, "force_checks": checks, "detected": any(not c["passed"] for c in checks)}
        passed = all(c["passed"] for case in cases for frame in case["frames"] for c in frame["force_checks"]) and all(frame["energy_change_check"]["passed"] for case in cases for frame in case["frames"][1:]) and all(c["detected"] for c in controls.values())
        artifacts = {p.name: bonded.sha(p) for p in sorted(base.iterdir()) if p.is_file()}
        return {"status": "passed" if passed else "failed", "cases": cases, "negative_controls": controls, "commands": commands, "artifact_sha256": artifacts}
    if args.work_dir:
        retained = str(args.work_dir.resolve())
        result = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-phase2-ewald-pairs-") as d:
            result = evaluate(Path(d) / "run")
    if bonded.sha(gumol) != gh or bonded.sha(gmx) != lh or bonded.sha(actual) != expected or bonded.sha(library) != bonded.LIBRARY_SHA256 or any(bonded.sha(ROOT / p) != h for p,h in pins.items()):
        raise ValueError("sources or binaries changed during the test")
    report = {"schema_version": 1, "status": result["status"], "purpose": "synthetic Amber direct Ewald exceptions beyond cutoff", "input_sha256": pins, "gumol_executable_sha256": gh, "gromacs_launcher_sha256": lh, "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": bonded.LIBRARY_SHA256, "gromacs_version": version, "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(), "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()), "execution_environment": {"OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"}, "temporary_artifact_directory": retained, "result": result, "build_command": ["cargo", "build", "--release", "-p", "gumol", "--example", "phase2_amber_ewald"], "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_phase02_amber_ewald_outside.py", "--gumol", "target/release/examples/phase2_amber_ewald", "--gmx", "PATH_TO_PINNED_GMX_D"], "limitations": "One synthetic stretched neutral charge pattern and topology, static direct Ewald; no PME, real systems, constraints, pressure, GPU or dynamics."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        sys.exit(1)


if __name__ == "__main__":
    main()
