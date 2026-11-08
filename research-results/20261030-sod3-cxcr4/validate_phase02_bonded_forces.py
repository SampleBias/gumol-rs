#!/usr/bin/env python3
"""Compare predeclared neutral bonded fixture forces with pinned GROMACS."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GATE = HERE / "gates/20261107/phase-02-engine"
FIXTURE = GATE / "bonded-force-fixture.json"
PROTOCOL = GATE / "BONDED_FORCE_PROTOCOL.md"
ENVIRONMENT = HERE / "gates/20261105/final-push/gromacs-environment.json"
LIBRARY_SHA256 = "8fc2b8c3a1ca0898bfdc2389ad8cbe5f2374ca8a785797068158f2c00c5c8899"
COMPONENTS = ("bond", "angle", "torsion")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate_fixture(fixture):
    if fixture.get("schema_version") != 1 or fixture.get("cell_nm") != 3.0 or fixture.get("mass_dalton") != 12.0:
        raise ValueError("unexpected fixture identity")
    frames = fixture.get("frames_nm")
    if not isinstance(frames, list) or len(frames) != 4:
        raise ValueError("expected four fixed frames")
    for frame in frames:
        if not isinstance(frame, list) or len(frame) != 5:
            raise ValueError("expected five atoms per frame")
        for position in frame:
            if not isinstance(position, list) or len(position) != 3:
                raise ValueError("invalid coordinate shape")
            for value in position:
                if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value) or abs(value * 1000 - round(value * 1000)) > 1e-9 or not 0 < value < 3:
                    raise ValueError("invalid or non-GRO-exact coordinate")
    if len({json.dumps(frame) for frame in frames}) != 4:
        raise ValueError("fixture frames must be distinct")


def xvg_row(path, expected_columns):
    rows = [line for line in path.read_text().splitlines() if line.strip() and not line.lstrip().startswith(("#", "@"))]
    if len(rows) != 1:
        raise ValueError(f"expected exactly one data row in {path}")
    values = [float(value) for value in rows[0].split()]
    if len(values) != expected_columns or not all(math.isfinite(value) for value in values):
        raise ValueError(f"invalid numeric data in {path}")
    return values


def verify_energy_legend(path):
    text = path.read_text()
    legends = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', text, re.MULTILINE)
    if legends != [("0", "Bond"), ("1", "Angle"), ("2", "Proper Dih.")] or '@    yaxis  label "(kJ/mol)"' not in text:
        raise ValueError("GROMACS energy component labels or units differ")


def compare(gumol, reference):
    if not isinstance(gumol, list) or not isinstance(reference, list) or len(gumol) != 4 or len(reference) != 4:
        raise ValueError("expected four result frames")
    for frames in (gumol, reference):
        for frame in frames:
            if set(frame) != {"energies_kj_mol", "forces_kj_mol_nm"} or set(frame["energies_kj_mol"]) != set(COMPONENTS):
                raise ValueError("unexpected result or energy components")
            forces = frame["forces_kj_mol_nm"]
            if not isinstance(forces, list) or len(forces) != 5 or any(not isinstance(v, list) or len(v) != 3 for v in forces):
                raise ValueError("invalid force shape")
            values = list(frame["energies_kj_mol"].values()) + [x for vector in forces for x in vector]
            if any(isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) for x in values):
                raise ValueError("non-finite or invalid energy/force")
    force_results, energy_results = [], []
    for frame_index, (actual, expected) in enumerate(zip(gumol, reference)):
        for atom in range(5):
            for axis in range(3):
                a, r = actual["forces_kj_mol_nm"][atom][axis], expected["forces_kj_mol_nm"][atom][axis]
                error, limit = abs(a - r), 0.01 + 0.0001 * abs(r)
                force_results.append({"frame": frame_index, "atom": atom, "axis": axis, "gumol": a, "reference": r,
                                      "absolute_error": error, "limit": limit, "passed": error <= limit})
        if frame_index:
            for component in COMPONENTS:
                a = actual["energies_kj_mol"][component] - gumol[0]["energies_kj_mol"][component]
                r = expected["energies_kj_mol"][component] - reference[0]["energies_kj_mol"][component]
                error, limit = abs(a - r), 0.01 + 0.00001 * abs(r)
                energy_results.append({"frame": frame_index, "component": component, "gumol_delta": a, "reference_delta": r,
                                       "absolute_error": error, "limit": limit, "passed": error <= limit})
    passed = all(x["passed"] for x in force_results + energy_results)
    return {"status": "passed" if passed else "failed", "force_checks": force_results, "energy_change_checks": energy_results,
            "max_force_error_kj_mol_nm": max(x["absolute_error"] for x in force_results),
            "max_energy_change_error_kj_mol": max(x["absolute_error"] for x in energy_results),
            "failed_force_checks": sum(not x["passed"] for x in force_results),
            "failed_energy_change_checks": sum(not x["passed"] for x in energy_results)}


def topology(f):
    lines = ["[ defaults ]", "1 2 no 1.0 1.0", "", "[ atomtypes ]", "CX 12.0 0.0 A 0.1 0.0", "",
             "[ moleculetype ]", "CHAIN 1", "", "[ atoms ]"]
    lines += [f"{i + 1} CX 1 CHN C{i + 1} 1 0.0 12.0" for i in range(5)]
    lines += ["", "[ bonds ]"]
    for bond in f["bonds"]:
        a, b = bond["atoms"]
        lines.append(f"{a + 1} {b + 1} 1 {bond['length_nm']:.12f} {bond['k_kj_mol_nm2']:.12f}")
    angle = f["angle"]
    a, b, c = angle["atoms"]
    lines += ["", "[ angles ]", f"{a + 1} {b + 1} {c + 1} 1 {math.degrees(angle['radians']):.14f} {angle['k_kj_mol_rad2']:.12f}"]
    torsion = f["torsion"]
    a, b, c, d = torsion["atoms"]
    lines += ["", "[ dihedrals ]", f"{a + 1} {b + 1} {c + 1} {d + 1} 1 {math.degrees(torsion['phase_radians']):.14f} {torsion['k_kj_mol']:.12f} {torsion['multiplicity']}",
              "", "[ system ]", "Phase 2 neutral bonded fixture", "", "[ molecules ]", "CHAIN 1", ""]
    return "\n".join(lines)


def gro(frame):
    lines = ["Phase 2 bonded fixture", "5"]
    for i, (x, y, z) in enumerate(frame):
        lines.append(f"{1:5d}{'CHN':<5}{('C' + str(i + 1)):>5}{i + 1:5d}{x:8.3f}{y:8.3f}{z:8.3f}{0.0:8.4f}{0.0:8.4f}{0.0:8.4f}")
    return "\n".join(lines + ["   3.00000   3.00000   3.00000", ""])


MDP = """integrator = md-vv
dt = 0.00001
nsteps = 0
cutoff-scheme = Verlet
nstlist = 1
verlet-buffer-tolerance = -1
rlist = 0.8
coulombtype = Cut-off
coulomb-modifier = None
rcoulomb = 0.8
vdwtype = Cut-off
vdw-modifier = None
rvdw = 0.8
DispCorr = no
pbc = xyz
constraints = none
continuation = yes
tcoupl = no
pcoupl = no
comm-mode = None
gen-vel = no
nstcalcenergy = 1
nstenergy = 1
nstlog = 1
nstxout = 1
nstvout = 0
nstfout = 1
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True, help="built phase2_bonded_reference example")
    parser.add_argument("--gmx", type=Path, required=True, help="pinned GROMACS launcher")
    parser.add_argument("--work-dir", type=Path, help="new directory for retained temporary outputs")
    args = parser.parse_args()
    env = {**os.environ, "OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"}
    for key in tuple(env):
        if key.startswith("LD_"):
            env.pop(key)
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_sha, gmx_sha = sha(gumol), sha(gmx)
    fixture = json.loads(FIXTURE.read_text())
    validate_fixture(fixture)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = actual.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if sha(actual) != expected or actual.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or sha(library) != LIBRARY_SHA256:
        raise ValueError("GROMACS binary or library differs from pinned reference")
    deps = subprocess.check_output(["ldd", str(actual)], env=env, text=True)
    lines = [line.strip() for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(lines) != 1 or Path(lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("unexpected GROMACS library resolution")
    sources = [FIXTURE, PROTOCOL, Path(__file__).resolve(), ROOT / "examples/phase2_bonded_reference.rs", ENVIRONMENT,
               ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "gumol-core/Cargo.toml"]
    sources += sorted((ROOT / "gumol-core/src").rglob("*.rs"))
    source_hashes = {str(path.relative_to(ROOT)): sha(path) for path in sources}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        commands = []
        logs = {}
        def run(command, data=None):
            commands.append([str(value) for value in command])
            process = subprocess.run(command, cwd=base, env=env, input=data, capture_output=True, text=True, timeout=60, errors="replace")
            log = base / f"command-{len(commands):02d}.log"
            log.write_text(process.stdout + "\n" + process.stderr)
            logs[log.name] = sha(log)
            if process.returncode != 0:
                raise RuntimeError(f"command failed: {command}\n{process.stderr[-4000:]}")
            return process.stdout
        actual_data = json.loads(run([str(gumol), str(FIXTURE)]))
        if actual_data.get("schema_version") != 1:
            raise ValueError("unsupported Gumol fixture output")
        (base / "fixture.top").write_text(topology(fixture))
        (base / "fixture.mdp").write_text(MDP)
        reference = []
        artifact_hashes = {"fixture.top": sha(base / "fixture.top"), "fixture.mdp": sha(base / "fixture.mdp")}
        for index, positions in enumerate(fixture["frames_nm"]):
            coord = base / f"frame-{index}.gro"
            coord.write_text(gro(positions))
            artifact_hashes[coord.name] = sha(coord)
            prefix = f"frame-{index}"
            run([str(gmx), "grompp", "-f", "fixture.mdp", "-c", coord.name, "-p", "fixture.top", "-o", f"{prefix}.tpr", "-maxwarn", "0"])
            run([str(gmx), "mdrun", "-s", f"{prefix}.tpr", "-deffnm", prefix, "-nt", "1", "-nb", "cpu"])
            run([str(gmx), "traj", "-s", f"{prefix}.tpr", "-f", f"{prefix}.trr", "-of", f"{prefix}-force.xvg", "-ox", f"{prefix}-coord.xvg", "-xvg", "none", "-fp"], "0\n")
            run([str(gmx), "energy", "-f", f"{prefix}.edr", "-o", f"{prefix}-energy.xvg", "-xvg", "xmgrace", "-dp"], "Bond\nAngle\nProper-Dih.\n0\n")
            force = xvg_row(base / f"{prefix}-force.xvg", 16)
            coords = xvg_row(base / f"{prefix}-coord.xvg", 16)
            energy_path = base / f"{prefix}-energy.xvg"
            verify_energy_legend(energy_path)
            energy = xvg_row(energy_path, 4)
            if force[0] != 0.0 or coords[0] != 0.0 or energy[0] != 0.0:
                raise ValueError("zero-step reference returned unexpected time")
            flat = [number for position in positions for number in position]
            if any(abs(a - b) > 1e-12 for a, b in zip(coords[1:], flat)):
                raise ValueError("GROMACS output coordinates differ from fixture")
            reference.append({"energies_kj_mol": dict(zip(COMPONENTS, energy[1:])),
                              "forces_kj_mol_nm": [force[1 + 3 * i: 4 + 3 * i] for i in range(5)]})
            for suffix in ("tpr", "trr", "edr", "gro", "log"):
                path = base / f"{prefix}.{suffix}"
                if path.is_file():
                    artifact_hashes[path.name] = sha(path)
            for suffix in ("force.xvg", "coord.xvg", "energy.xvg"):
                path = base / f"{prefix}-{suffix}"
                artifact_hashes[path.name] = sha(path)
        result = compare(actual_data["frames"], reference)
        return {"comparison": result, "gumol_frames": actual_data["frames"], "gromacs_frames": reference,
                "input_and_output_sha256": artifact_hashes, "commands": commands, "command_log_sha256": logs}

    if args.work_dir:
        retained = str(args.work_dir.resolve())
        result = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-phase02-bonded-") as temporary:
            result = evaluate(Path(temporary) / "fixture")
    if sha(gumol) != gumol_sha or sha(gmx) != gmx_sha or sha(actual) != expected or sha(library) != LIBRARY_SHA256 or any(sha(ROOT / name) != digest for name, digest in source_hashes.items()):
        raise ValueError("fixture, sources or executables changed during comparison")
    report = {"schema_version": 1, "status": result["comparison"]["status"], "purpose": "synthetic static bonded force and energy change reference comparison",
              "input_sha256": source_hashes, "gumol_executable_sha256": gumol_sha, "gromacs_launcher_sha256": gmx_sha,
              "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": LIBRARY_SHA256,
              "gromacs_version": version, "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "execution_environment": {"OMP_NUM_THREADS": "1", "RAYON_NUM_THREADS": "1"},
              "temporary_artifact_directory": retained, "result": result,
              "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_phase02_bonded_forces.py", "--gumol", "target/release/examples/phase2_bonded_reference", "--gmx", "PATH_TO_PINNED_GMX_D"],
              "limitations": "Five-atom static bonded-only CPU fixture; not Amber import, nonbonded, constraints, pressure, dynamics, protein/membrane or production validation."}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] != "passed":
        sys.exit(1)


if __name__ == "__main__":
    main()
