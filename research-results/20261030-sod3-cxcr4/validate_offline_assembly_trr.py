#!/usr/bin/env python3
"""Independently compare recorded version-3 TRR observables on a small fixture."""

import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import tempfile
import tomllib

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROTOCOL = HERE / "gates/20261107/assembly-offline-v3/TRR_REFERENCE_PROTOCOL.md"
ENVIRONMENT = HERE / "gates/20261105/final-push/gromacs-environment.json"
LIMITS = {"rmsd_angstrom": 2e-4, "rg_angstrom": 2e-4, "rmsf_angstrom": 2e-4, "time_ps": 1e-8}
IMAGES = np.asarray(list(itertools.product((-1, 0, 1), repeat=3)), dtype=float)
FRAMES = 20
THREAD_ENV = {"RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def make_inputs(directory):
    def floats(values):
        return "".join(f"{value:16.8E}" for value in values) + "\n"

    def ints(values):
        return "".join(f"{value:8d}" for value in values) + "\n"

    sections = [
        ("CHARGE", "5E16.8", floats([0.0] * 4)),
        ("MASS", "5E16.8", floats([12.0, 14.0, 16.0, 10.0])),
        ("ATOM_TYPE_INDEX", "10I8", ints([1] * 4)),
        ("NONBONDED_PARM_INDEX", "10I8", ints([1])),
        ("BOND_FORCE_CONSTANT", "5E16.8", floats([100.0])),
        ("BOND_EQUIL_VALUE", "5E16.8", floats([1.0])),
        ("BONDS_WITHOUT_HYDROGEN", "10I8", ints([0, 3, 1, 6, 9, 1])),
        ("LENNARD_JONES_ACOEF", "5E16.8", floats([0.0])),
        ("LENNARD_JONES_BCOEF", "5E16.8", floats([0.0])),
        ("AMBER_ATOM_TYPE", "20a4", "CT  CT  CT  CT  \n"),
    ]
    topology = "%FLAG TITLE\n%FORMAT(20a4)\nsynthetic\n" + "".join(
        f"%FLAG {name}\n%FORMAT({fmt})\n{body}" for name, fmt, body in sections
    )
    (directory / "fixture.prmtop").write_text(topology)
    (directory / "fixture.inpcrd").write_text(
        "assembly\n       4\n"
        " 14.4 0.1 0.2  -14.8 0.7 0.3  -14.1 1.2 0.1  -13.3 1.0 0.6\n"
        " 0 0 0  0 0 0  0 0 0  0 0 0\n"
        " 30 30 30 90 90 90\n"
    )
    (directory / "run.toml").write_text(
        "[input]\nversion = 1\n[[systems]]\n"
        "amber_prmtop = 'fixture.prmtop'\namber_inpcrd = 'fixture.inpcrd'\n"
        "velocities = {init = '300 K', seed = 11}\n[[simulations]]\nnsteps = 20\n"
        "outputs = [{type = 'Trajectory', file = 'segment.trr', frequency = 1}]\n"
        "[simulations.propagator]\ntype = 'MolecularDynamics'\ntimestep = '0.1 fs'\n"
        "thermostat = {type = 'CSVR', temperature = '300 K', timestep = 100, seed = 17}\n"
    )
    (directory / "selections.toml").write_text(
        "timestep = '0.1 fs'\nblock = '1 fs'\n[[selection]]\nname = 'assembly'\n"
        "index = [0, 1, 2, 3]\n[[observable]]\nname = 'rg'\nkind = 'rg'\nselection = 'assembly'\n"
        "[[observable]]\nname = 'rmsd'\nkind = 'rmsd'\nselection = 'assembly'\n"
        "[[observable]]\nname = 'rmsf'\nkind = 'rmsf'\nselection = 'assembly'\n"
    )
    policy = {"policy_schema_version": 1, "root_atom": 0, "member_representative_atoms": [0, 2],
              "max_bond_angstrom_bits": "4000000000000000",
              "links": [{"first_atom": 0, "second_atom": 2, "max_distance_angstrom_bits": "4008000000000000"}]}
    (directory / "policy.json").write_text(json.dumps(policy, sort_keys=True) + "\n")


def read_topology(path):
    """Read the two fixed-width Amber flags needed by this fixture."""
    sections = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith("%FLAG "):
            name = line[6:].strip()
            if name in sections:
                raise ValueError("duplicate Amber topology flag")
            sections[name] = []
        elif not line.startswith("%FORMAT") and name is not None:
            sections[name].append(line)
    def fields(flag, width, convert):
        return [convert(line[i:i + width]) for line in sections[flag] for i in range(0, len(line), width) if line[i:i + width].strip()]
    masses = np.asarray(fields("MASS", 16, float))
    entries = fields("BONDS_WITHOUT_HYDROGEN", 8, int)
    if masses.shape != (4,) or len(entries) != 6 or any(entries[i] % 3 for i in (0, 1, 3, 4)):
        raise ValueError("unexpected Amber topology layout")
    bonds = sorted((entries[i] // 3, entries[i + 1] // 3) for i in (0, 3))
    if bonds != [(0, 1), (2, 3)] or not np.array_equal(masses, [12.0, 14.0, 16.0, 10.0]):
        raise ValueError("topology differs from the declared fixture")
    return masses, bonds


def read_dump(text):
    """Decode indexed GROMACS diagnostic coordinates, steps and times."""
    sections = re.split(r"(?m)^.*?\bframe\s+(\d+):\s*$", text)
    if sections[0].strip() or len(sections) != 1 + 2 * FRAMES:
        raise ValueError("unexpected GROMACS frame boundaries")
    steps, times, cells, coordinates = [], [], [], []
    number = r"[+-]?\d\.\d{5}e[+-]\d{2,3}"
    for expected in range(FRAMES):
        if int(sections[1 + 2 * expected]) != expected:
            raise ValueError("GROMACS frame indexes are not consecutive")
        frame = sections[2 + 2 * expected]
        header = re.findall(r"natoms=\s*(\d+)\s+step=\s*(\d+)\s+time=\s*([+\-0-9.eE]+)\s+lambda=", frame)
        if len(header) != 1 or int(header[0][0]) != 4:
            raise ValueError("unexpected GROMACS atom count or frame header")
        steps.append(int(header[0][1]))
        times.append(float(header[0][2]))
        def vectors(name, count):
            rows = re.findall(rf"(?m)^\s*{name}\[\s*(\d+)\]=\{{\s*({number})\s*,\s*({number})\s*,\s*({number})\s*\}}\s*$", frame)
            if len(rows) != count or [int(row[0]) for row in rows] != list(range(count)):
                raise ValueError(f"unexpected GROMACS {name} rows or numeric precision")
            return [[float(value) * 10.0 for value in row[1:]] for row in rows]
        cells.append(vectors("box", 3))
        coordinates.append(vectors("x", 4))
    steps = np.asarray(steps)
    times = np.asarray(times)
    cells = np.asarray(cells)
    coordinates = np.asarray(coordinates)
    if not np.isfinite(times).all() or not np.isfinite(cells).all() or not np.isfinite(coordinates).all():
        raise ValueError("GROMACS dump contains non-finite values")
    if np.max(np.abs(coordinates)) >= 30.0:
        raise ValueError("coordinates exceed the declared text-precision domain")
    if not np.allclose(times, np.arange(1, FRAMES + 1) * 0.0001, atol=LIMITS["time_ps"], rtol=0):
        raise ValueError("decoded frame times differ from the declared schedule")
    return steps, times, cells, coordinates, "six significant decimal digits in nm"


def read_report(path):
    lines = path.read_text().splitlines()
    headers = [i for i, line in enumerate(lines) if line == "# step time_ps rg rmsd"]
    rmsf_headers = [i for i, line in enumerate(lines) if line == "# rmsf rmsf selection assembly"]
    if len(headers) != 1 or len(rmsf_headers) != 1 or not lines or lines[-1] != "# gumol analysis end":
        raise ValueError("analysis report headers or finalization differ")
    data = []
    for line in lines[headers[0] + 1:]:
        if line.startswith("#"):
            break
        columns = line.split()
        if len(columns) != 4:
            raise ValueError("invalid analysis sample row")
        data.append([float(value) for value in columns])
    start = rmsf_headers[0] + 1
    if lines[start] != "# index atom residue residue_number rmsf_A":
        raise ValueError("invalid RMSF header")
    rmsf = []
    for line in lines[start + 1:]:
        if line.startswith("#"):
            break
        columns = line.split()
        if len(columns) not in (4, 5) or int(columns[0]) != len(rmsf):
            raise ValueError("invalid RMSF atom row")
        rmsf.append(float(columns[-1]))
    rows = np.asarray(data)
    rmsf = np.asarray(rmsf)
    if rows.shape != (FRAMES, 4) or rmsf.shape != (4,) or not np.isfinite(rows).all() or not np.isfinite(rmsf).all():
        raise ValueError("analysis has non-finite values or wrong row counts")
    if not np.array_equal(rows[:, 0], np.arange(1, FRAMES + 1)):
        raise ValueError("analysis steps differ from the fixture")
    return rows, rmsf


def reconstruct(frame, lengths, bonds, bond_bound, link, link_bound):
    """Find unique bond and link images by direct enumeration."""
    whole = frame.copy()
    for first, second in bonds:
        vectors = frame[second] + IMAGES * lengths - frame[first]
        norms = np.linalg.norm(vectors, axis=1)
        valid = vectors[(norms > 1e-10) & (norms < bond_bound - 1e-10)]
        if len(valid) != 1:
            raise ValueError("bond image is not uniquely bounded")
        whole[second] = frame[first] + valid[0]
    first, second = link
    candidates = whole[second] + IMAGES * lengths - whole[first]
    norms = np.linalg.norm(candidates, axis=1)
    valid = np.flatnonzero((norms > 1e-10) & (norms < link_bound - 1e-10))
    if len(valid) != 1:
        raise ValueError("assembly image is not uniquely bounded")
    whole[2:4] += IMAGES[valid[0]] * lengths
    return whole


def calculate(frames, lengths, masses, bonds):
    whole = np.asarray([reconstruct(frame, lengths, bonds, 2.0, (0, 2), 3.0) for frame in frames])
    reference = whole[0]
    reference_center = reference.mean(axis=0)
    target = reference - reference_center
    singular_values = np.linalg.svd(target, compute_uv=False)
    if singular_values[-1] < 1e-6:
        raise ValueError("reference fit is degenerate")
    aligned = []
    for coordinates in whole:
        mobile = coordinates - coordinates.mean(axis=0)
        left, fit_singular, right = np.linalg.svd(mobile.T @ target)
        if fit_singular[-1] < 1e-12:
            raise ValueError("a frame has a degenerate alignment")
        correction = np.eye(3)
        correction[2, 2] = 1.0 if np.linalg.det(left @ right) >= 0.0 else -1.0
        aligned.append(mobile @ left @ correction @ right + reference_center)
    aligned = np.asarray(aligned)
    rmsd = np.sqrt(np.mean(np.sum((aligned - reference) ** 2, axis=2), axis=1))
    mean = aligned.mean(axis=0)
    rmsf = np.sqrt(np.mean(np.sum((aligned - mean) ** 2, axis=2), axis=0))
    centers = np.average(whole, axis=1, weights=masses)
    rg = np.sqrt(np.sum(masses[None, :] * np.sum((whole - centers[:, None, :]) ** 2, axis=2), axis=1) / masses.sum())
    return rmsd, rmsf, rg, singular_values


def compare_values(rows, rmsf_actual, times, rmsd, rmsf, rg):
    if rows.shape != (FRAMES, 4) or rmsf_actual.shape != (4,) or times.shape != (FRAMES,) or rmsd.shape != (FRAMES,) or rmsf.shape != (4,) or rg.shape != (FRAMES,):
        raise ValueError("comparison arrays have unexpected shapes")
    differences = {
        "rmsd_angstrom": np.abs(rows[:, 3] - rmsd),
        "rg_angstrom": np.abs(rows[:, 2] - rg),
        "rmsf_angstrom": np.abs(rmsf_actual - rmsf),
        "time_ps": np.abs(rows[:, 1] - times),
    }
    for name, values in differences.items():
        if not np.isfinite(values).all() or float(values.max()) > LIMITS[name]:
            raise ValueError(f"{name} exceeds the declared tolerance: {values.max()}")
    return differences


def run_reference(gumol, gmx, directory):
    directory.mkdir(parents=True, exist_ok=False)
    gumol_hash = sha256(gumol)
    gmx_hash = sha256(gmx)
    make_inputs(directory)
    input_hashes = {name: sha256(directory / name) for name in ("fixture.prmtop", "fixture.inpcrd", "run.toml", "selections.toml", "policy.json")}
    commands = []
    def run(command, *, json_output=True):
        commands.append([str(item) for item in command])
        result = subprocess.run(command, cwd=directory, capture_output=True, text=True, env={**os.environ, **THREAD_ENV})
        if result.returncode:
            raise RuntimeError(f"command failed: {command}\n{result.stdout}\n{result.stderr}")
        return json.loads(result.stdout) if json_output else result.stdout
    attempt = directory / "attempt"
    analysis = directory / "analysis"
    run([str(gumol), "isolated-run", "--capture-final", "--run-id", "numpy-trr", "--attempt-id", "1", "--attempt", str(attempt), str(directory / "run.toml")])
    source_sha = sha256(attempt / "record.json")
    selection_sha = sha256(directory / "selections.toml")
    policy_sha = sha256(directory / "policy.json")
    run([str(gumol), "offline-analysis", "--attempt", str(attempt), "--selections", str(directory / "selections.toml"), "--assembly-policy", str(directory / "policy.json"), "--output", str(analysis), "--record-sha256", source_sha, "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha])
    record_sha = sha256(analysis / "record.json")
    verified = run([str(gumol), "verify-offline-analysis", "--analysis", str(analysis), "--record-sha256", source_sha, "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha, "--analysis-record-sha256", record_sha])
    if not all(verified["detail"][key] for key in ("source_record_digest_matched", "selections_digest_matched", "assembly_policy_digest_matched", "analysis_record_digest_matched")):
        raise ValueError("offline verification did not match every supplied digest")
    record = json.loads((analysis / "record.json").read_text())
    topology = attempt / "inputs/amber_prmtop.prmtop"
    trajectory = analysis / "trajectory.trr"
    original_trajectory = attempt / "outputs/segment.trr"
    capture = attempt / "capture.json"
    snapshot_policy = analysis / "assembly-policy.json"
    snapshot_selection = analysis / "selections.toml"
    report = analysis / "analysis.txt"
    if record["schema_version"] != 3 or record["state"] != "completed" or record["frames_analyzed"] != FRAMES or record["coordinate_policy"] != "anchored-assembly-orthorhombic-v1":
        raise ValueError("unexpected offline record")
    if sha256(topology) != record["source"]["topology_sha256"] or sha256(topology) != input_hashes["fixture.prmtop"] or sha256(trajectory) != record["trajectory_snapshot"]["sha256"] or sha256(trajectory) != sha256(original_trajectory) or sha256(trajectory) != record["source"]["segment"]["sha256"] or sha256(report) != record["report"]["sha256"] or sha256(capture) != record["source"]["capture_sha256"] or record["source"]["record_sha256"] != source_sha:
        raise ValueError("recorded topology, trajectory or report identity differs")
    if sha256(snapshot_policy) != policy_sha or sha256(snapshot_selection) != selection_sha or record["assembly_policy"]["sha256"] != policy_sha or record["selections"]["sha256"] != selection_sha:
        raise ValueError("policy or selections snapshot differs")
    checked_files = {path: sha256(path) for path in (attempt / "record.json", analysis / "record.json", topology, trajectory, original_trajectory, capture, snapshot_policy, snapshot_selection, report)}
    selections = tomllib.loads(snapshot_selection.read_text())
    if selections["selection"][0]["index"] != [0, 1, 2, 3] or record["resolved_selections"]["assembly"] != [0, 1, 2, 3]:
        raise ValueError("recorded selections differ from the declared fixture")
    if [(item["name"], item["kind"], item["selection"]) for item in selections["observable"]] != [("rg", "rg", "assembly"), ("rmsd", "rmsd", "assembly"), ("rmsf", "rmsf", "assembly")]:
        raise ValueError("observable definitions differ from the declared fixture")
    expected_policy = {"policy_schema_version": 1, "root_atom": 0, "member_representative_atoms": [0, 2],
                       "max_bond_angstrom_bits": "4000000000000000",
                       "links": [{"first_atom": 0, "second_atom": 2, "max_distance_angstrom_bits": "4008000000000000"}]}
    if json.loads(snapshot_policy.read_text()) != expected_policy:
        raise ValueError("recorded policy differs from the declared fixture")
    expected_reconstruction = {"version": 1, "method": "bonded-components-explicit-link-graph-per-frame", "cell": "fixed-orthorhombic", "max_bond_angstrom_bits": "4000000000000000", "root_atom": 0, "root_molecule_id": 0,
                               "members": [{"representative_atom": 0, "molecule_id": 0, "atom_indices": [0, 1], "bond_pairs": [[0, 1]]}, {"representative_atom": 2, "molecule_id": 1, "atom_indices": [2, 3], "bond_pairs": [[2, 3]]}],
                               "links": expected_policy["links"]}
    if record["reconstruction"] != expected_reconstruction:
        raise ValueError("recorded reconstruction metadata differs from the declared topology and policy")
    annotation = f"# coordinate_policy anchored-assembly-orthorhombic-v1 root_atom 0 components 2 policy_sha256 {policy_sha}"
    if report.read_text().splitlines().count(annotation) != 1:
        raise ValueError("report policy annotation differs from the recorded policy")
    masses, bonds = read_topology(topology)
    dump = run([str(gmx), "dump", "-f", str(trajectory)], json_output=False)
    (directory / "gromacs-dump.txt").write_text(dump)
    steps, times, cells, frames, precision = read_dump(dump)
    rows, rmsf_actual = read_report(report)
    lengths = np.asarray([30.0, 30.0, 30.0])
    if not np.array_equal(steps, np.arange(1, FRAMES + 1)) or not np.allclose(cells, np.diag(lengths)[None, :, :], atol=1e-5, rtol=0):
        raise ValueError("decoded step sequence or cell differs")
    if abs(frames[0, 1, 0] - frames[0, 0, 0]) <= 15 or abs(frames[0, 2, 0] - frames[0, 0, 0]) <= 15:
        raise ValueError("fixture does not exercise the declared boundary crossings")
    rmsd, rmsf, rg, singular = calculate(frames, lengths, masses, bonds)
    if np.max(rmsd) <= 1e-5 or np.max(rmsf) <= 1e-5:
        raise ValueError("fixture motion is too small to validate the observables")
    differences = compare_values(rows, rmsf_actual, times, rmsd, rmsf, rg)
    if sha256(gumol) != gumol_hash or sha256(gmx) != gmx_hash or any(sha256(path) != expected for path, expected in checked_files.items()) or any(sha256(directory / name) != expected for name, expected in input_hashes.items()):
        raise ValueError("an executable or checked input changed during the comparison")
    return {
        "schema_version": 1, "status": "passed", "purpose": "version-3 recorded TRR multiframe observable comparison",
        "protocol_sha256": sha256(PROTOCOL), "reference_script_sha256": sha256(Path(__file__).resolve()),
        "cargo_toml_sha256": sha256(ROOT / "Cargo.toml"), "cargo_lock_sha256": sha256(ROOT / "Cargo.lock"),
        "offline_source_sha256": sha256(ROOT / "src/run_record/diagnostic/offline.rs"),
        "policy_source_sha256": sha256(ROOT / "src/run_record/diagnostic/offline_assembly.rs"),
        "assembly_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/assembly.rs"),
        "reconstruction_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/reconstruct.rs"),
        "alignment_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/kabsch.rs"),
        "geometry_source_sha256": sha256(ROOT / "gumol-sim/src/analysis/geometry.rs"),
        "trajectory_adapter_source_sha256": sha256(ROOT / "gumol-core/src/sys/chfl.rs"),
        "analysis_output_source_sha256": sha256(ROOT / "gumol-sim/src/output/analysis.rs"),
        "gumol_executable_sha256": gumol_hash, "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
        "rustc_version": subprocess.check_output(["rustc", "--version"], text=True).strip(),
        "cargo_version": subprocess.check_output(["cargo", "--version"], text=True).strip(),
        "python_version": sys.version.split()[0], "numpy_version": np.__version__, "platform": platform.platform(),
        "gromacs_launcher_sha256": gmx_hash, "gromacs_dump_sha256": sha256(directory / "gromacs-dump.txt"),
        "input_sha256": input_hashes,
        "source_record_sha256": source_sha, "analysis_record_sha256": record_sha,
        "trajectory_sha256": sha256(trajectory), "report_sha256": sha256(report),
        "commands": commands, "execution_environment": THREAD_ENV, "gromacs_dump_precision": precision, "frames": FRAMES,
        "reproduction_commands": [["cargo", "build", "-p", "gumol", "--release", "--bin", "gumol"], ["python3", "research-results/20261030-sod3-cxcr4/validate_offline_assembly_trr.py", "--gumol", "target/release/gumol", "--gmx", "PATH_TO_PINNED_GMX_D"]],
        "reference_fit_singular_values_angstrom": singular.tolist(),
        "limits": LIMITS, "maximum_absolute_differences": {key: float(value.max()) for key, value in differences.items()},
        "absolute_differences": {key: value.tolist() for key, value in differences.items()},
        "observed": {"steps": steps.tolist(), "time_ps": rows[:, 1].tolist(), "rg_angstrom": rows[:, 2].tolist(), "rmsd_angstrom": rows[:, 3].tolist(), "rmsf_angstrom": rmsf_actual.tolist()},
        "reference": {"decoded_time_ps": times.tolist(), "rg_angstrom": rg.tolist(), "rmsd_angstrom": rmsd.tolist(), "rmsf_angstrom": rmsf.tolist()},
        "maximum_reference_rmsd_angstrom": float(np.max(rmsd)), "maximum_reference_rmsf_angstrom": float(np.max(rmsf)),
        "limitations": "GROMACS decodes the TRR; NumPy independently images and analyzes this small synthetic fixture. No independent assembly MD-engine simulation or study-model validation.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new directory to retain diagnostic artifacts")
    args = parser.parse_args()
    gumol = args.gumol.resolve(strict=True)
    gmx = args.gmx.resolve(strict=True)
    version = subprocess.check_output([str(gmx), "--version"], text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    if sha256(actual) != expected or "Precision:           double" not in version:
        raise ValueError("GROMACS executable differs from the pinned double-precision binary")
    if args.work_dir:
        result = run_reference(gumol, gmx, args.work_dir.resolve())
        result["temporary_artifact_directory"] = str(args.work_dir.resolve())
        result["temporary_artifacts_retained"] = True
    else:
        with tempfile.TemporaryDirectory(prefix="gumol-v3-trr-reference-") as temporary:
            result = run_reference(gumol, gmx, Path(temporary) / "fixture")
        result["temporary_artifact_directory"] = None
        result["temporary_artifacts_retained"] = False
    if sha256(actual) != expected:
        raise ValueError("GROMACS executable changed during the comparison")
    result["gromacs_actual_binary_sha256"] = expected
    result["gromacs_version"] = version
    result["gromacs_environment_record_sha256"] = sha256(ENVIRONMENT)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
