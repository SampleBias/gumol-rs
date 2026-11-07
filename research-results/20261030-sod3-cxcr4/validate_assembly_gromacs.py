#!/usr/bin/env python3
"""Compare synthetic multicomponent imaging with pinned GROMACS tools."""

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

from validate_whole_molecule_gromacs import read_gro, read_xvg


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIXTURE = HERE / "fixtures/assembly_gromacs_reference.json"
FOLLOWUP = HERE / "fixtures/assembly_gromacs_followup.json"
PROTOCOL = HERE / "gates/20261107/assembly-imaging/GROMACS_ASSEMBLY_PROTOCOL.md"
ENVIRONMENT = HERE / "gates/20261105/final-push/gromacs-environment.json"
LIMITS = {"root_relative_angstrom": 0.021, "bond_vector_angstrom": 0.021,
          "link_vector_angstrom": 0.021, "rg_angstrom": 0.02,
          "rmsd_angstrom": 0.02, "rmsf_angstrom": 0.02}
THREAD_ENV = {"RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_rmsf(path, atoms, *, allow_nonfinite=False):
    rows = [line.split() for line in path.read_text().splitlines() if line.strip() and not line.startswith(("#", "@"))]
    values = np.asarray([[float(row[0]), float(row[1]) * 10.0] for row in rows])
    if values.shape != (atoms, 2) or not np.isfinite(values[:, 0]).all() or not np.array_equal(values[:, 0], np.arange(1, atoms + 1)):
        raise ValueError("invalid GROMACS RMSF atom rows")
    if not allow_nonfinite and not np.isfinite(values[:, 1]).all():
        raise ValueError("GROMACS RMSF contains non-finite values")
    return values[:, 1]


def gro_frame(coordinates, cell, time):
    lines = [f"synthetic t= {time:.3f}", str(len(coordinates))]
    for index, xyz in enumerate(coordinates):
        residue = index // 2 + 1
        name = "C1" if index % 2 == 0 else "C2"
        lines.append(f"{residue:5d}{'MOL':<5}{name:>5}{index + 1:5d}" + "".join(f"{value / 10:8.3f}" for value in xyz))
    lines.append("".join(f"{value / 10:10.5f}" for value in cell))
    return "\n".join(lines) + "\n"


def fixture_inputs(case, fixture, directory):
    frames = case["frames"]
    atoms = len(case["reference_whole"])
    if len(frames) != 2 or atoms < 4 or atoms % 2 or any(len(frame) != atoms for frame in frames):
        raise ValueError("fixture requires two equal-size frames of bonded pairs")
    if fixture["mass"] != 12.0 or fixture["cell"] != [20.0, 20.0, 20.0]:
        raise ValueError("fixture differs from the declared mass or cell")
    reference = np.asarray(case["reference_whole"], dtype=float)
    if reference.shape != (atoms, 3) or not np.isfinite(reference).all():
        raise ValueError("invalid reference coordinates")
    if np.linalg.svd(reference - reference.mean(axis=0), compute_uv=False)[-1] < 1e-6:
        raise ValueError("reference fit is degenerate")
    (directory / "wrapped.gro").write_text("".join(gro_frame(frame, fixture["cell"], t) for t, frame in enumerate(frames)))
    (directory / "reference.gro").write_text(gro_frame(case["reference_whole"], fixture["cell"], 0))
    (directory / "fixture.top").write_text(
        "[ defaults ]\n1 2 yes 0.5 0.5\n[ atomtypes ]\nX 12.0 0.0 A 0.3 0.0\n"
        "[ moleculetype ]\nMOL 1\n[ atoms ]\n1 X 1 MOL C1 1 0.0 12.0\n2 X 1 MOL C2 2 0.0 12.0\n"
        "[ bonds ]\n1 2 1 0.1 100\n[ system ]\nsynthetic assembly\n[ molecules ]\n"
        f"MOL {atoms // 2}\n"
    )
    (directory / "fixture.mdp").write_text(
        "integrator = md\nnsteps = 0\ncutoff-scheme = Verlet\nnstlist = 10\n"
        "rlist = 0.8\nrcoulomb = 0.8\nrvdw = 0.8\ncoulombtype = cutoff\nvdwtype = cutoff\n"
        "pbc = xyz\nnstcomm = 0\n"
    )
    return atoms


def compare_case(case, gumol, cluster, rg, rmsd, rmsf):
    expected = np.asarray(gumol["coordinates"], dtype=float)
    metrics = np.asarray(gumol["rg_rmsd"], dtype=float)
    fluctuations = np.asarray(gumol["rmsf"], dtype=float)
    atoms = len(case["reference_whole"])
    if expected.shape != (2, atoms, 3) or cluster.shape != expected.shape or metrics.shape != (2, 2) or fluctuations.shape != (atoms,) or rg.shape != (2,) or rmsd.shape != (2,) or rmsf.shape != (atoms,):
        raise ValueError("comparison arrays have wrong dimensions")
    if not all(np.isfinite(value).all() for value in (expected, cluster, metrics, fluctuations, rg, rmsd)):
        raise ValueError("comparison contains non-finite values")
    singular_values = []
    for frame in list(expected) + list(cluster):
        smallest = float(np.linalg.svd(frame - frame.mean(axis=0), compute_uv=False)[-1])
        singular_values.append(smallest)
        if smallest < 1e-6:
            raise ValueError("a fitted frame is geometrically degenerate")
    rmsf_finite = bool(np.isfinite(rmsf).all())
    if not rmsf_finite and case["role"] != "policy-probe":
        raise ValueError("GROMACS RMSF contains non-finite values")
    # Confirm the supplied GROMACS fit reference matches Gumol's first image.
    reference = np.asarray(case["reference_whole"], dtype=float)
    if np.max(np.abs(expected[0] - reference)) > 1e-9:
        raise ValueError("declared reference does not match Gumol's first assembly image")
    root = case["root"]
    relative_gmx = cluster - cluster[:, root:root + 1, :]
    relative_gumol = expected - expected[:, root:root + 1, :]
    bonds = np.asarray([[index, index + 1] for index in range(0, atoms, 2)])
    links = np.asarray([[int(first), int(second)] for first, second, _ in case["links"]])
    differences = {
        "root_relative_angstrom": float(np.max(np.abs(relative_gmx - relative_gumol))),
        "bond_vector_angstrom": float(np.max(np.abs((cluster[:, bonds[:, 1]] - cluster[:, bonds[:, 0]]) - (expected[:, bonds[:, 1]] - expected[:, bonds[:, 0]])))),
        "link_vector_angstrom": float(np.max(np.abs((cluster[:, links[:, 1]] - cluster[:, links[:, 0]]) - (expected[:, links[:, 1]] - expected[:, links[:, 0]])))),
        "rg_angstrom": float(np.max(np.abs(rg - metrics[:, 0]))),
        "rmsd_angstrom": float(np.max(np.abs(rmsd - metrics[:, 1]))),
        "rmsf_angstrom": float(np.max(np.abs(rmsf - fluctuations))) if rmsf_finite else None,
    }
    link_distances = [[float(np.linalg.norm(frame[int(b)] - frame[int(a)])) for a, b, _ in case["links"]] for frame in cluster]
    link_satisfied = [[0.0 < distance < case["links"][i][2] for i, distance in enumerate(frame)] for frame in link_distances]
    gumol_link_distances = [[float(np.linalg.norm(frame[int(b)] - frame[int(a)])) for a, b, _ in case["links"]] for frame in expected]
    if not all(0.0 < distance < case["links"][i][2] for frame in gumol_link_distances for i, distance in enumerate(frame)):
        raise ValueError("Gumol image does not satisfy the fixture's explicit links")
    if case["role"] == "agreement":
        passed = all(differences[name] <= limit for name, limit in LIMITS.items()) and all(all(row) for row in link_satisfied)
        classification = "within-limits" if passed else "outside-limits"
    elif case["role"] == "policy-probe":
        passed = None
        classification = "different-images" if differences["root_relative_angstrom"] > LIMITS["root_relative_angstrom"] else "same-images-within-limit"
    else:
        raise ValueError("unknown fixture role")
    return {
        "id": case["id"], "role": case["role"], "classification": classification,
        "passed": passed, "maximum_absolute_differences": differences,
        "minimum_fitted_frame_singular_value_angstrom": min(singular_values),
        "gromacs_link_distances_angstrom": link_distances, "gromacs_links_satisfied": link_satisfied,
        "gumol_link_distances_angstrom": gumol_link_distances,
        "gromacs_root_relative_angstrom": relative_gmx.tolist(), "gumol_root_relative_angstrom": relative_gumol.tolist(),
        "gromacs_rg_angstrom": rg.tolist(), "gumol_rg_angstrom": metrics[:, 0].tolist(),
        "gromacs_rmsd_angstrom": rmsd.tolist(), "gumol_rmsd_angstrom": metrics[:, 1].tolist(),
        "gromacs_rmsf_status": "finite" if rmsf_finite else "nonfinite",
        "gromacs_rmsf_angstrom": [float(value) if np.isfinite(value) else None for value in rmsf],
        "gumol_rmsf_angstrom": fluctuations.tolist(),
    }


def comparison_status(results):
    agreements = [result for result in results if result["role"] == "agreement"]
    if not agreements:
        raise ValueError("fixture has no agreement case")
    if not all(result["passed"] for result in agreements):
        return "failed"
    if any(result["gromacs_rmsf_status"] != "finite" for result in results):
        return "partial"
    return "passed"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new temporary directory to retain diagnostic files")
    args = parser.parse_args()
    gmx = args.gmx.resolve(strict=True)
    version = subprocess.check_output([str(gmx), "--version"], text=True, stderr=subprocess.STDOUT)
    executable = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected_hash = json.loads(ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    if sha256(executable) != expected_hash or "Precision:           double" not in version:
        raise ValueError("GROMACS executable differs from the pinned double-precision build")
    source_paths = [FIXTURE, FOLLOWUP, PROTOCOL, ENVIRONMENT, Path(__file__).resolve(), ROOT / "Cargo.toml", ROOT / "Cargo.lock",
                    HERE / "validate_whole_molecule_gromacs.py", ROOT / "examples/assembly_gromacs_reference.rs",
                    ROOT / "gumol-sim/src/analysis/assembly.rs", ROOT / "gumol-sim/src/analysis/reconstruct.rs",
                    ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "gumol-sim/src/analysis/geometry.rs"]
    source_hashes = {path: sha256(path) for path in source_paths}
    launcher_hash = sha256(gmx)
    fixture = json.loads(FIXTURE.read_text())
    followup = json.loads(FOLLOWUP.read_text())
    if any(fixture[key] != followup[key] for key in ("cell", "mass", "max_bond")):
        raise ValueError("follow-up uses different fixture conventions")
    env = {**os.environ, **THREAD_ENV}
    cargo_commands = [["cargo", "run", "--quiet", "--example", "assembly_gromacs_reference", "--", str(path)] for path in (FIXTURE, FOLLOWUP)]
    outputs = [json.loads(subprocess.check_output(command, cwd=ROOT, env=env, text=True)) for command in cargo_commands]
    metadata = json.loads(subprocess.check_output(["cargo", "metadata", "--no-deps", "--format-version", "1"], cwd=ROOT, env=env, text=True))
    gumol_executable = Path(metadata["target_directory"]) / "debug/examples/assembly_gromacs_reference"
    gumol_executable_sha = sha256(gumol_executable)
    fixture["cases"].extend(followup["cases"])
    gumol = {"cases": outputs[0]["cases"] + outputs[1]["cases"]}
    if len(gumol["cases"]) != len(fixture["cases"]) or [item["id"] for item in gumol["cases"]] != [item["id"] for item in fixture["cases"]]:
        raise ValueError("Gumol output cases differ from the fixture")

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        results = []
        for case, gumol_case in zip(fixture["cases"], gumol["cases"]):
            directory = base / case["id"]
            directory.mkdir()
            atoms = fixture_inputs(case, fixture, directory)
            input_sha = {name: sha256(directory / name) for name in ("wrapped.gro", "reference.gro", "fixture.top", "fixture.mdp")}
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
            cluster = read_gro(directory / "cluster.gro", atoms, 2)
            rg = read_xvg(directory / "rg.xvg", 2)
            rmsd = read_xvg(directory / "rmsd.xvg", 2)
            rmsf = read_rmsf(directory / "rmsf.xvg", atoms, allow_nonfinite=case["role"] == "policy-probe")
            result = compare_case(case, gumol_case, cluster, rg, rmsd, rmsf)
            if case["id"] == "star_policy_probe":
                run(["rmsf", "-f", "cluster.gro", "-s", "fixture.tpr", "-o", "rmsf-nofit.xvg", "-xvg", "none", "-nofit"], "0\n")
                nofit = read_rmsf(directory / "rmsf-nofit.xvg", atoms, allow_nonfinite=True)
                result["post_observation_nofit"] = {
                    "status": "finite" if np.isfinite(nofit).all() else "nonfinite",
                    "rmsf_angstrom": [float(value) if np.isfinite(value) else None for value in nofit],
                    "comparison": "diagnostic only; no-fit RMSF includes global translation and is not equivalent to fitted RMSF",
                    "output_sha256": sha256(directory / "rmsf-nofit.xvg"),
                    "xvg_rows_as_written": (directory / "rmsf-nofit.xvg").read_text().splitlines(),
                }
            if any(sha256(directory / name) != digest for name, digest in input_sha.items()):
                raise ValueError("GROMACS input changed during the comparison")
            result["commands"] = commands
            result["interactive_group_selections"] = {"whole": [0], "cluster": [0, 0], "rms": [0, 0], "rmsf": [0]}
            if case["id"] == "star_policy_probe":
                result["interactive_group_selections"]["rmsf_nofit"] = [0]
            result["input_sha256"] = input_sha
            result["output_sha256"] = {name: sha256(directory / name) for name in ("fixture.tpr", "mdout.mdp", "whole.gro", "cluster.gro", "rg.xvg", "rmsd.xvg", "rmsf.xvg")}
            result["command_log_sha256"] = {path.name: sha256(path) for path in sorted(directory.glob("command-*.log"))}
            result["xvg_rows_as_written"] = {name: (directory / name).read_text().splitlines() for name in ("rg.xvg", "rmsd.xvg", "rmsf.xvg")}
            results.append(result)
        return results

    if args.work_dir:
        results = evaluate(args.work_dir.resolve())
        retained = str(args.work_dir.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="gumol-gmx-assembly-") as temporary:
            results = evaluate(Path(temporary) / "fixture")
        retained = None
    if sha256(executable) != expected_hash or sha256(gmx) != launcher_hash or sha256(gumol_executable) != gumol_executable_sha or any(sha256(path) != digest for path, digest in source_hashes.items()):
        raise ValueError("a source file or executable changed during the comparison")
    status = comparison_status(results)
    original_protocol = PROTOCOL.read_text().split("\n## Post-observation follow-up\n", 1)[0]
    record = {
        "schema_version": 1, "status": status,
        "purpose": "synthetic multicomponent GROMACS imaging and observable comparison",
        "fixture_sha256": sha256(FIXTURE), "followup_fixture_sha256": sha256(FOLLOWUP),
        "protocol_sha256": sha256(PROTOCOL), "prospective_protocol_prefix_sha256": hashlib.sha256(original_protocol.encode()).hexdigest(),
        "reference_script_sha256": sha256(Path(__file__).resolve()),
        "gro_reader_source_sha256": sha256(HERE / "validate_whole_molecule_gromacs.py"),
        "cargo_toml_sha256": sha256(ROOT / "Cargo.toml"), "cargo_lock_sha256": sha256(ROOT / "Cargo.lock"),
        "rust_example_sha256": sha256(ROOT / "examples/assembly_gromacs_reference.rs"),
        "assembly_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/assembly.rs"),
        "reconstruction_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/reconstruct.rs"),
        "alignment_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/kabsch.rs"),
        "geometry_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/geometry.rs"),
        "gromacs_launcher_sha256": launcher_hash, "gromacs_actual_binary_sha256": expected_hash,
        "gumol_example_executable_sha256": gumol_executable_sha,
        "gromacs_environment_record_sha256": sha256(ENVIRONMENT), "gromacs_version": version,
        "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
        "rustc_version": subprocess.check_output(["rustc", "--version"], text=True).strip(),
        "cargo_version": subprocess.check_output(["cargo", "--version"], text=True).strip(),
        "python_version": sys.version.split()[0], "numpy_version": np.__version__, "platform": platform.platform(),
        "gumol_commands": cargo_commands, "execution_environment": THREAD_ENV,
        "reproduction_command": ["python3", "research-results/20261030-sod3-cxcr4/validate_assembly_gromacs.py", "--gmx", "PATH_TO_PINNED_GMX_D"],
        "gro_precision_nm": 0.001, "limits": LIMITS, "cases": results,
        "temporary_artifact_directory": retained,
        "status_scope": "Agreement failure yields failed; non-finite probe RMSF yields partial and a nonzero exit. Policy probes are descriptive and do not receive passing metric status.",
        "limitations": "The original policy probe produced non-finite GROMACS RMSF; the separate non-rigid follow-up was chosen after this observation. Synthetic static coordinates; no independent dynamics, study system, force-field, triclinic, no-jump or periodic-SASA validation.",
    }
    print(json.dumps(record, indent=2, allow_nan=False))
    return 0 if status == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
