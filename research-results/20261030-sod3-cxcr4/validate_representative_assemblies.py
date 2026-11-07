#!/usr/bin/env python3
"""Compare larger synthetic linked assemblies against GROMACS imaging."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile

import numpy as np

import validate_assembly_gromacs as earlier
from validate_whole_molecule_gromacs import read_gro, read_xvg


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIXTURE = HERE / "fixtures/assembly_representative_reference.json"
PROTOCOL = HERE / "gates/20261107/assembly-imaging/REPRESENTATIVE_PROTOCOL.md"
LIMITS = {"root_relative_angstrom": 0.021, "bond_vector_angstrom": 0.021,
          "link_vector_angstrom": 0.021, "rg_angstrom": 0.02,
          "rmsd_angstrom": 0.02, "rmsf_angstrom": 0.02}
THREAD_ENV = {"RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def frame_inputs(fixture, case):
    lengths = np.asarray(fixture["cell"], dtype=float)
    centers = np.asarray(case["centers"], dtype=float)
    offsets = np.asarray(fixture["local_offsets"], dtype=float)
    deformation = np.asarray(fixture["deformation_per_frame"], dtype=float)
    translation = np.asarray(fixture["translation_per_frame"], dtype=float)
    if lengths.shape != (3,) or not np.array_equal(lengths, [30, 30, 30]) or centers.ndim != 2 or centers.shape[1] != 3 or len(centers) not in (3, 4) or offsets.shape != (4, 3) or deformation.shape != (4, 3) or translation.shape != (3,) or fixture["frame_count"] != 5 or fixture["mass"] != 12.0:
        raise ValueError("fixture differs from the declared synthetic domain")
    whole = (centers[:, None, :] + offsets[None, :, :]).reshape(-1, 3)
    frames = np.asarray([((centers[:, None, :] + offsets[None, :, :] + step * (translation[None, None, :] + deformation[None, :, :])) % lengths).reshape(-1, 3) for step in range(5)])
    if not np.isfinite(whole).all() or not np.isfinite(frames).all():
        raise ValueError("non-finite fixture coordinates")
    return whole, frames


def gro_frame(positions, lengths, time):
    lines = [f"synthetic t= {time:.3f}", str(len(positions))]
    for index, xyz in enumerate(positions):
        lines.append(f"{index // 4 + 1:5d}{'MOL':<5}{('C' + str(index % 4 + 1)):>5}{index + 1:5d}" + "".join(f"{value / 10:8.3f}" for value in xyz))
    lines.append("".join(f"{value / 10:10.5f}" for value in lengths))
    return "\n".join(lines) + "\n"


def write_inputs(directory, fixture, case):
    whole, frames = frame_inputs(fixture, case)
    (directory / "wrapped.gro").write_text("".join(gro_frame(frame, fixture["cell"], i) for i, frame in enumerate(frames)))
    (directory / "reference.gro").write_text(gro_frame(whole, fixture["cell"], 0))
    atoms = "".join(f"{i} X 1 MOL C{i} {i} 0.0 12.0\n" for i in range(1, 5))
    (directory / "fixture.top").write_text(
        "[ defaults ]\n1 2 yes 0.5 0.5\n[ atomtypes ]\nX 12.0 0.0 A 0.3 0.0\n"
        "[ moleculetype ]\nMOL 3\n[ atoms ]\n" + atoms +
        "[ bonds ]\n1 2 1 0.1 100\n2 3 1 0.1 100\n3 4 1 0.1 100\n"
        "[ system ]\nsynthetic assembly\n[ molecules ]\n" + f"MOL {len(case['centers'])}\n"
    )
    (directory / "fixture.mdp").write_text(
        "integrator = md\nnsteps = 0\ncutoff-scheme = Verlet\nnstlist = 10\n"
        "rlist = 1.0\nrcoulomb = 1.0\nrvdw = 1.0\ncoulombtype = cutoff\nvdwtype = cutoff\n"
        "pbc = xyz\nnstcomm = 0\n"
    )
    return whole, frames


def compare(fixture, case, gumol, cluster, rg, rmsd, rmsf):
    whole, raw = frame_inputs(fixture, case)
    atoms = len(whole)
    expected = np.asarray(gumol["coordinates"], dtype=float)
    generated = np.asarray(gumol["raw_frames"], dtype=float)
    metrics = np.asarray(gumol["rg_rmsd"], dtype=float)
    fluctuations = np.asarray(gumol["rmsf"], dtype=float)
    if expected.shape != (5, atoms, 3) or cluster.shape != expected.shape or generated.shape != expected.shape or metrics.shape != (5, 2) or fluctuations.shape != (atoms,) or rg.shape != (5,) or rmsd.shape != (5,) or rmsf.shape != (atoms,):
        raise ValueError("comparison has unexpected dimensions")
    if not all(np.isfinite(value).all() for value in (expected, cluster, generated, metrics, fluctuations, rg, rmsd)):
        raise ValueError("comparison has non-finite input")
    if np.max(np.abs(generated - raw)) > 1e-9 or np.max(np.abs(expected[0] - whole)) > 1e-9:
        raise ValueError("independent fixture generation or first-frame reconstruction differs")
    if np.max(metrics[:, 1]) <= 1e-4 or np.max(fluctuations) <= 1e-4:
        raise ValueError("fixture motion is too small")
    singular = [float(np.linalg.svd(frame - frame.mean(axis=0), compute_uv=False)[-1]) for frame in list(expected) + list(cluster)]
    if min(singular) < 1e-6:
        raise ValueError("fit is geometrically degenerate")
    relative_gmx = cluster - cluster[:, :1, :]
    relative_gumol = expected - expected[:, :1, :]
    bonds = np.asarray([[base + i, base + i + 1] for base in range(0, atoms, 4) for i in range(3)])
    links = np.asarray([[0, base] for base in range(4, atoms, 4)])
    finite_rmsf = bool(np.isfinite(rmsf).all())
    diffs = {
        "root_relative_angstrom": float(np.max(np.abs(relative_gmx - relative_gumol))),
        "bond_vector_angstrom": float(np.max(np.abs((cluster[:, bonds[:, 1]] - cluster[:, bonds[:, 0]]) - (expected[:, bonds[:, 1]] - expected[:, bonds[:, 0]])))),
        "link_vector_angstrom": float(np.max(np.abs((cluster[:, links[:, 1]] - cluster[:, links[:, 0]]) - (expected[:, links[:, 1]] - expected[:, links[:, 0]])))),
        "rg_angstrom": float(np.max(np.abs(rg - metrics[:, 0]))),
        "rmsd_angstrom": float(np.max(np.abs(rmsd - metrics[:, 1]))),
        "rmsf_angstrom": float(np.max(np.abs(rmsf - fluctuations))) if finite_rmsf else None,
    }
    link_distances = np.linalg.norm(cluster[:, links[:, 1]] - cluster[:, links[:, 0]], axis=2)
    links_valid = bool(np.all((link_distances > 0) & (link_distances < fixture["max_link"])))
    passed = finite_rmsf and links_valid and all(diffs[name] <= limit for name, limit in LIMITS.items())
    return {"id": case["id"], "status": "passed" if passed else "partial", "atoms": atoms, "components": len(case["centers"]), "frames": 5,
            "maximum_absolute_differences": diffs, "minimum_fitted_frame_singular_value_angstrom": min(singular),
            "gromacs_links_satisfied": links_valid, "gromacs_link_distances_angstrom": link_distances.tolist(),
            "gromacs_rmsf_status": "finite" if finite_rmsf else "nonfinite",
            "gromacs_rg_angstrom": rg.tolist(), "gumol_rg_angstrom": metrics[:, 0].tolist(),
            "gromacs_rmsd_angstrom": rmsd.tolist(), "gumol_rmsd_angstrom": metrics[:, 1].tolist(),
            "gromacs_rmsf_angstrom": [float(x) if np.isfinite(x) else None for x in rmsf], "gumol_rmsf_angstrom": fluctuations.tolist(),
            "gromacs_root_relative_angstrom": relative_gmx.tolist(), "gumol_root_relative_angstrom": relative_gumol.tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new temporary directory to retain diagnostic files")
    args = parser.parse_args()
    gmx = args.gmx.resolve(strict=True)
    version = subprocess.check_output([str(gmx), "--version"], stderr=subprocess.STDOUT, text=True)
    executable = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected_binary = json.loads(earlier.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    if sha256(executable) != expected_binary or "Precision:           double" not in version:
        raise ValueError("GROMACS is not the pinned double-precision binary")
    sources = [FIXTURE, PROTOCOL, earlier.ENVIRONMENT, Path(__file__).resolve(), Path(earlier.__file__).resolve(), HERE / "validate_whole_molecule_gromacs.py", ROOT / "examples/assembly_representative_reference.rs", ROOT / "gumol-sim/src/analysis/assembly.rs", ROOT / "gumol-sim/src/analysis/reconstruct.rs", ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "gumol-sim/src/analysis/geometry.rs", ROOT / "Cargo.toml", ROOT / "Cargo.lock"]
    source_hashes = {path: sha256(path) for path in sources}
    launcher_hash = sha256(gmx)
    fixture = json.loads(FIXTURE.read_text())
    env = {**os.environ, **THREAD_ENV}
    cargo = ["cargo", "run", "--quiet", "--example", "assembly_representative_reference", "--", str(FIXTURE)]
    gumol = json.loads(subprocess.check_output(cargo, cwd=ROOT, env=env, text=True))
    metadata = json.loads(subprocess.check_output(["cargo", "metadata", "--no-deps", "--format-version", "1"], cwd=ROOT, env=env, text=True))
    gumol_binary = Path(metadata["target_directory"]) / "debug/examples/assembly_representative_reference"
    gumol_sha = sha256(gumol_binary)
    if [item["id"] for item in gumol["cases"]] != [item["id"] for item in fixture["cases"]]:
        raise ValueError("Gumol result cases differ")

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        results = []
        for case, gumol_case in zip(fixture["cases"], gumol["cases"]):
            directory = base / case["id"]
            directory.mkdir()
            whole, _ = write_inputs(directory, fixture, case)
            atoms = len(whole)
            inputs = {name: sha256(directory / name) for name in ("wrapped.gro", "reference.gro", "fixture.top", "fixture.mdp")}
            commands = []
            def run(arguments, input_text=""):
                commands.append(["gmx_d", *arguments])
                process = subprocess.run([str(gmx), *arguments], input=input_text, cwd=directory, env=env, capture_output=True, text=True)
                (directory / f"command-{len(commands):02d}-{arguments[0]}.log").write_text(process.stdout + "\n" + process.stderr)
                if process.returncode:
                    raise RuntimeError(f"GROMACS command failed: {arguments}\n{process.stdout}\n{process.stderr}")
            run(["grompp", "-f", "fixture.mdp", "-c", "reference.gro", "-p", "fixture.top", "-o", "fixture.tpr", "-po", "mdout.mdp"])
            run(["trjconv", "-f", "wrapped.gro", "-s", "fixture.tpr", "-o", "whole.gro", "-pbc", "whole"], "0\n")
            run(["trjconv", "-f", "whole.gro", "-s", "fixture.tpr", "-o", "cluster.gro", "-pbc", "cluster"], "0\n0\n")
            run(["gyrate", "-f", "cluster.gro", "-s", "fixture.tpr", "-o", "rg.xvg", "-xvg", "none", "-normpbc", "-sel", "all"])
            run(["rms", "-f", "cluster.gro", "-s", "fixture.tpr", "-o", "rmsd.xvg", "-xvg", "none", "-nomw", "-nopbc", "-fit", "rot+trans"], "0\n0\n")
            run(["rmsf", "-f", "cluster.gro", "-s", "fixture.tpr", "-o", "rmsf.xvg", "-xvg", "none", "-fit"], "0\n")
            cluster = read_gro(directory / "cluster.gro", atoms, 5)
            rg = read_xvg(directory / "rg.xvg", 5)
            rmsd = read_xvg(directory / "rmsd.xvg", 5)
            rmsf = earlier.read_rmsf(directory / "rmsf.xvg", atoms, allow_nonfinite=True)
            result = compare(fixture, case, gumol_case, cluster, rg, rmsd, rmsf)
            if any(sha256(directory / name) != digest for name, digest in inputs.items()):
                raise ValueError("GROMACS input changed during the comparison")
            result["commands"] = commands
            result["interactive_group_selections"] = {"whole": [0], "cluster": [0, 0], "rms": [0, 0], "rmsf": [0]}
            result["input_sha256"] = inputs
            result["output_sha256"] = {name: sha256(directory / name) for name in ("fixture.tpr", "mdout.mdp", "whole.gro", "cluster.gro", "rg.xvg", "rmsd.xvg", "rmsf.xvg")}
            result["command_log_sha256"] = {path.name: sha256(path) for path in sorted(directory.glob("command-*.log"))}
            result["xvg_rows_as_written"] = {name: (directory / name).read_text().splitlines() for name in ("rg.xvg", "rmsd.xvg", "rmsf.xvg")}
            results.append(result)
        return results

    if args.work_dir:
        results = evaluate(args.work_dir.resolve())
        retained = str(args.work_dir.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="gumol-gmx-expanded-") as temporary:
            results = evaluate(Path(temporary) / "fixture")
        retained = None
    if sha256(executable) != expected_binary or sha256(gmx) != launcher_hash or sha256(gumol_binary) != gumol_sha or any(sha256(path) != digest for path, digest in source_hashes.items()):
        raise ValueError("an executable or source changed during the comparison")
    passed = all(item["status"] == "passed" for item in results)
    record = {"schema_version": 1, "status": "passed" if passed else "partial", "purpose": "larger synthetic GROMACS assembly imaging and observable comparison",
              "fixture_sha256": sha256(FIXTURE), "protocol_sha256": sha256(PROTOCOL), "reference_script_sha256": sha256(Path(__file__).resolve()),
              "earlier_harness_sha256": sha256(Path(earlier.__file__).resolve()), "gro_reader_sha256": sha256(HERE / "validate_whole_molecule_gromacs.py"),
              "rust_example_sha256": sha256(ROOT / "examples/assembly_representative_reference.rs"), "gumol_example_executable_sha256": gumol_sha,
              "assembly_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/assembly.rs"), "reconstruction_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/reconstruct.rs"),
              "alignment_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/kabsch.rs"), "geometry_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/geometry.rs"),
              "cargo_toml_sha256": sha256(ROOT / "Cargo.toml"), "cargo_lock_sha256": sha256(ROOT / "Cargo.lock"),
              "gromacs_launcher_sha256": launcher_hash, "gromacs_actual_binary_sha256": expected_binary, "gromacs_version": version,
              "gromacs_environment_record_sha256": sha256(earlier.ENVIRONMENT),
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "rustc_version": subprocess.check_output(["rustc", "--version"], text=True).strip(), "cargo_version": subprocess.check_output(["cargo", "--version"], text=True).strip(),
              "python_version": sys.version.split()[0], "numpy_version": np.__version__, "platform": platform.platform(),
              "gumol_command": cargo, "execution_environment": THREAD_ENV, "gro_precision_nm": 0.001, "limits": LIMITS,
              "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_representative_assemblies.py", "--gmx", "PATH_TO_PINNED_GMX_D"],
              "cases": results, "temporary_artifact_directory": retained,
              "limitations": "Five static frames of 12- and 16-atom synthetic assemblies; no independent dynamics, study model, force-field, triclinic, no-jump or periodic-SASA validation."}
    print(json.dumps(record, indent=2, allow_nan=False))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
