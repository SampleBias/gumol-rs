#!/usr/bin/env python3
"""Compare recorded assembly analysis with independently decoded TRR frames."""

import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import tomllib

import numpy as np

import diagnose_gromacs_rmsf_precision as precision
import reproduce_gromacs_rmsf_moments as pinned
import validate_offline_assembly_trr as earlier

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROTOCOL = HERE / "gates/20261107/assembly-offline-v3/MULTISELECTION_TRR_PROTOCOL.md"
SELECTIONS = {"whole": [0, 1, 2, 3, 4, 5], "core": [0, 1, 2, 3], "mixed": [0, 2, 4, 5]}
MASSES = [12.0, 14.0, 16.0, 10.0, 15.0, 11.0]
BONDS = [(0, 1), (2, 3), (4, 5)]
FRAMES = 20
TEMPERATURES = [30, 300]
LIMIT = 5e-7
TIME_LIMIT = 1e-8
IMAGES = np.asarray(list(itertools.product((-1, 0, 1), repeat=3)), dtype=float)
THREADS = {"RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def policy_value():
    return {"policy_schema_version": 1, "root_atom": 0, "member_representative_atoms": [0, 2, 4],
            "max_bond_angstrom_bits": "4000000000000000", "links": [
                {"first_atom": 0, "second_atom": atom, "max_distance_angstrom_bits": "4008000000000000"}
                for atom in (2, 4)]}


def make_inputs(directory, temperature):
    def floats(values):
        return "".join("".join(f"{value:16.8E}" for value in values[start:start + 5]) + "\n" for start in range(0, len(values), 5))
    def ints(values):
        return "".join(f"{value:8d}" for value in values) + "\n"
    sections = [("CHARGE", "5E16.8", floats([0] * 6)), ("MASS", "5E16.8", floats(MASSES)),
                ("ATOM_TYPE_INDEX", "10I8", ints([1] * 6)), ("NONBONDED_PARM_INDEX", "10I8", ints([1])),
                ("BOND_FORCE_CONSTANT", "5E16.8", floats([100])), ("BOND_EQUIL_VALUE", "5E16.8", floats([1])),
                ("BONDS_WITHOUT_HYDROGEN", "10I8", ints([0, 3, 1, 6, 9, 1, 12, 15, 1])),
                ("LENNARD_JONES_ACOEF", "5E16.8", floats([0])), ("LENNARD_JONES_BCOEF", "5E16.8", floats([0])),
                ("AMBER_ATOM_TYPE", "20a4", "CT  CT  CT  CT  CT  CT  \n")]
    (directory / "fixture.prmtop").write_text("%FLAG TITLE\n%FORMAT(20a4)\nsynthetic\n" + "".join(f"%FLAG {name}\n%FORMAT({fmt})\n{body}" for name, fmt, body in sections))
    (directory / "fixture.inpcrd").write_text(
        "assembly\n       6\n"
        " 14.4 0.1 0.2  -14.8 0.7 0.3  -14.1 1.2 0.1\n"
        " -13.3 1.0 0.6  14.8 -1.1 0.6  -14.7 -1.2 1.2\n"
        " 0 0 0  0 0 0  0 0 0\n 0 0 0  0 0 0  0 0 0\n"
        " 30 30 30 90 90 90\n")
    (directory / "run.toml").write_text(
        "[input]\nversion = 1\n[[systems]]\namber_prmtop = 'fixture.prmtop'\namber_inpcrd = 'fixture.inpcrd'\n"
        f"velocities = {{init = '{temperature} K', seed = 11}}\n[[simulations]]\nnsteps = 20\n"
        "outputs = [{type = 'Trajectory', file = 'segment.trr', frequency = 1}]\n"
        "[simulations.propagator]\ntype = 'MolecularDynamics'\ntimestep = '0.1 fs'\n"
        f"thermostat = {{type = 'CSVR', temperature = '{temperature} K', timestep = 100, seed = 17}}\n")
    selections = "timestep = '0.1 fs'\nblock = '1 fs'\n"
    for name, indices in SELECTIONS.items():
        selections += f"[[selection]]\nname = '{name}'\nindex = {indices}\n"
    for name in SELECTIONS:
        for kind in ("rg", "rmsd", "rmsf"):
            selections += f"[[observable]]\nname = '{name}_{kind}'\nkind = '{kind}'\nselection = '{name}'\n"
    (directory / "selections.toml").write_text(selections)
    (directory / "policy.json").write_text(json.dumps(policy_value(), sort_keys=True) + "\n")


def read_topology(path):
    sections = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith("%FLAG "):
            name = line[6:].strip()
            if name in sections:
                raise ValueError("duplicate topology flag")
            sections[name] = []
        elif name is not None and not line.startswith("%FORMAT"):
            sections[name].append(line)
    def fields(flag, width, convert):
        return [convert(line[i:i + width]) for line in sections[flag] for i in range(0, len(line), width) if line[i:i + width].strip()]
    masses = np.asarray(fields("MASS", 16, float))
    entries = fields("BONDS_WITHOUT_HYDROGEN", 8, int)
    if len(entries) != 9 or any(entries[i] % 3 for i in (0, 1, 3, 4, 6, 7)):
        raise ValueError("invalid recorded bonds")
    bonds = [(entries[i] // 3, entries[i + 1] // 3) for i in (0, 3, 6)]
    if not np.array_equal(masses, MASSES) or bonds != BONDS:
        raise ValueError("recorded topology differs from declared masses or bonds")
    return masses, bonds


def read_g96(path):
    lines = path.read_text(errors="replace").splitlines()
    frames, cells, steps, times = [], [], [], []
    for pos, line in enumerate(lines):
        if line.strip() == "TIMESTEP":
            fields = lines[pos + 1].split()
            if len(fields) != 2 or lines[pos + 2].strip() != "END":
                raise ValueError("invalid G96 timestep block")
            steps.append(int(fields[0]))
            times.append(float(fields[1]))
        elif line.strip() == "POSITIONRED":
            rows = [row.split() for row in lines[pos + 1:pos + 7]]
            if len(rows) != 6 or lines[pos + 7].strip() != "END" or any(len(row) != 3 or any(not re.fullmatch(r"[+-]?\d+\.\d{9}", v) for v in row) for row in rows):
                raise ValueError("invalid G96 positions or decimal precision")
            frames.append([[float(v) * 10 for v in row] for row in rows])
        elif line.strip() == "BOX":
            fields = lines[pos + 1].split()
            if len(fields) != 9 or lines[pos + 2].strip() != "END":
                raise ValueError("invalid G96 box")
            cells.append([float(v) * 10 for v in fields])
    frames, cells, steps, times = map(np.asarray, (frames, cells, steps, times))
    if frames.shape != (FRAMES, 6, 3) or cells.shape != (FRAMES, 9) or steps.shape != (FRAMES,) or times.shape != (FRAMES,) or not np.isfinite(frames).all() or not np.isfinite(cells).all() or not np.isfinite(times).all():
        raise ValueError("invalid G96 frame data")
    if not np.array_equal(steps, np.arange(1, FRAMES + 1)) or not np.allclose(times, np.arange(1, FRAMES + 1) * 0.0001, atol=TIME_LIMIT, rtol=0):
        raise ValueError("unexpected G96 steps or times")
    if not np.allclose(cells, [30, 30, 30, 0, 0, 0, 0, 0, 0], atol=1e-8, rtol=0):
        raise ValueError("unexpected G96 cell")
    return steps, times, frames


def reconstruct(frame, lengths):
    """Enumerate images for three pairs and the two declared root links."""
    whole = frame.copy()
    for first, second in BONDS:
        vectors = frame[second] + IMAGES * lengths - frame[first]
        norm = np.linalg.norm(vectors, axis=1)
        valid = np.flatnonzero((norm > 1e-10) & (norm < 2.0 - 1e-10))
        if len(valid) != 1:
            raise ValueError("bond image is not uniquely bounded")
        whole[second] = frame[first] + vectors[valid[0]]
    for component in (2, 4):
        vectors = whole[component] + IMAGES * lengths - whole[0]
        norm = np.linalg.norm(vectors, axis=1)
        valid = np.flatnonzero((norm > 1e-10) & (norm < 3.0 - 1e-10))
        if len(valid) != 1:
            raise ValueError("assembly link image is not uniquely bounded")
        whole[component:component + 2] += IMAGES[valid[0]] * lengths
    return whole


def calculate(whole, masses, indices):
    selected = whole[:, indices, :]
    reference = selected[0]
    target = reference - reference.mean(axis=0)
    singular = np.linalg.svd(target, compute_uv=False)
    if singular[-1] < 1e-6:
        raise ValueError("reference selection has a degenerate fit")
    aligned = []
    for frame in selected:
        mobile = frame - frame.mean(axis=0)
        left, values, right = np.linalg.svd(mobile.T @ target)
        if values[-1] < 1e-12:
            raise ValueError("frame selection has a degenerate fit")
        correction = np.eye(3)
        correction[2, 2] = 1 if np.linalg.det(left @ right) >= 0 else -1
        aligned.append(mobile @ left @ correction @ right)
    aligned = np.asarray(aligned)
    rmsd = np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=2), axis=1))
    offsets = aligned - aligned[:1]
    centered = offsets - offsets.mean(axis=0)
    rmsf = np.sqrt(np.mean(np.sum(centered * centered, axis=2), axis=0))
    weights = masses[indices]
    centers = np.average(selected, axis=1, weights=weights)
    rg = np.sqrt(np.sum(weights[None, :] * np.sum((selected - centers[:, None, :]) ** 2, axis=2), axis=1) / weights.sum())
    return {"rg": rg, "rmsd": rmsd, "rmsf": rmsf, "singular": singular}


def read_report(path):
    lines = path.read_text().splitlines()
    names = [f"{name}_{kind}" for name in SELECTIONS for kind in ("rg", "rmsd")]
    header = "# step time_ps " + " ".join(names)
    if lines.count(header) != 1 or not lines or lines[-1] != "# gumol analysis end":
        raise ValueError("report header or completion marker differs")
    index = lines.index(header) + 1
    data = []
    while index < len(lines) and not lines[index].startswith("#"):
        row = lines[index].split()
        if len(row) != 2 + len(names):
            raise ValueError("bad scalar row")
        data.append([float(value) for value in row])
        index += 1
    data = np.asarray(data)
    if data.shape != (FRAMES, 2 + len(names)) or not np.isfinite(data).all() or not np.array_equal(data[:, 0], np.arange(1, FRAMES + 1)):
        raise ValueError("bad scalar frames or step order")
    fluctuations = {}
    for name, indices in SELECTIONS.items():
        section = f"# rmsf {name}_rmsf selection {name}"
        if lines.count(section) != 1:
            raise ValueError("missing or duplicate RMSF section")
        start = lines.index(section) + 1
        if lines[start] != "# index atom residue residue_number rmsf_A":
            raise ValueError("bad RMSF column header")
        rows = []
        start += 1
        while start < len(lines) and not lines[start].startswith("#"):
            row = lines[start].split()
            if len(row) not in (4, 5):
                raise ValueError("bad RMSF row")
            rows.append((int(row[0]), float(row[-1])))
            start += 1
        if [row[0] for row in rows] != indices or not np.isfinite([row[1] for row in rows]).all():
            raise ValueError("bad RMSF atom indices or values")
        fluctuations[name] = np.asarray([row[1] for row in rows])
    return data, fluctuations


def run_condition(gumol, gmx, directory, temperature, env):
    directory.mkdir(parents=True, exist_ok=False)
    make_inputs(directory, temperature)
    input_names = ("fixture.prmtop", "fixture.inpcrd", "run.toml", "selections.toml", "policy.json")
    input_hashes = {name: sha(directory / name) for name in input_names}
    commands, logs = [], {}

    def run(command, *, stdin="", json_output=True):
        commands.append([str(item) for item in command])
        result = subprocess.run(command, input=stdin, cwd=directory, capture_output=True, text=True, errors="replace", env=env)
        log = directory / f"command-{len(commands):02d}.log"
        log.write_text(result.stdout + "\n" + result.stderr)
        logs[log.name] = sha(log)
        if result.returncode:
            raise RuntimeError(f"command failed ({result.returncode}): {command}\n{result.stdout}\n{result.stderr}")
        return json.loads(result.stdout) if json_output else result.stdout

    attempt, analysis = directory / "attempt", directory / "analysis"
    run([str(gumol), "isolated-run", "--capture-final", "--run-id", f"multiselection-{temperature}", "--attempt-id", "1", "--attempt", str(attempt), str(directory / "run.toml")])
    source_sha, selection_sha, policy_sha = sha(attempt / "record.json"), input_hashes["selections.toml"], input_hashes["policy.json"]
    run([str(gumol), "offline-analysis", "--attempt", str(attempt), "--selections", str(directory / "selections.toml"), "--assembly-policy", str(directory / "policy.json"), "--output", str(analysis), "--record-sha256", source_sha, "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha])
    record_sha = sha(analysis / "record.json")
    verified = run([str(gumol), "verify-offline-analysis", "--analysis", str(analysis), "--record-sha256", source_sha, "--selections-sha256", selection_sha, "--assembly-policy-sha256", policy_sha, "--analysis-record-sha256", record_sha])
    if not all(verified["detail"].get(key) is True for key in ("source_record_digest_matched", "selections_digest_matched", "assembly_policy_digest_matched", "analysis_record_digest_matched")):
        raise ValueError("verification did not match all four supplied pins")
    record = json.loads((analysis / "record.json").read_text())
    topology, trajectory = attempt / "inputs/amber_prmtop.prmtop", analysis / "trajectory.trr"
    original, capture, report = attempt / "outputs/segment.trr", attempt / "capture.json", analysis / "analysis.txt"
    snap_policy, snap_selection = analysis / "assembly-policy.json", analysis / "selections.toml"
    if record["schema_version"] != 3 or record["state"] != "completed" or record["frames_analyzed"] != FRAMES or record["coordinate_policy"] != "anchored-assembly-orthorhombic-v1" or record["reference"] != "first-trajectory-frame":
        raise ValueError("unexpected offline record")
    if sha(topology) != input_hashes["fixture.prmtop"] or sha(topology) != record["source"]["topology_sha256"] or sha(trajectory) != record["trajectory_snapshot"]["sha256"] or sha(trajectory) != sha(original) or sha(trajectory) != record["source"]["segment"]["sha256"] or sha(report) != record["report"]["sha256"] or sha(capture) != record["source"]["capture_sha256"] or record["source"]["record_sha256"] != source_sha:
        raise ValueError("source, segment, topology or report identity differs")
    if sha(snap_policy) != policy_sha or sha(snap_selection) != selection_sha or record["assembly_policy"]["sha256"] != policy_sha or record["selections"]["sha256"] != selection_sha or json.loads(snap_policy.read_text()) != policy_value():
        raise ValueError("policy or selections snapshot differs")
    if record["resolved_selections"] != SELECTIONS:
        raise ValueError("resolved selection indices differ")
    expected_reconstruction = {"version": 1, "method": "bonded-components-explicit-link-graph-per-frame", "cell": "fixed-orthorhombic", "max_bond_angstrom_bits": "4000000000000000", "root_atom": 0, "root_molecule_id": 0,
                               "members": [{"representative_atom": index, "molecule_id": index // 2, "atom_indices": [index, index + 1], "bond_pairs": [[index, index + 1]]} for index in (0, 2, 4)], "links": policy_value()["links"]}
    if record["reconstruction"] != expected_reconstruction:
        raise ValueError("recorded reconstruction differs from declared topology")
    selection_data = tomllib.loads(snap_selection.read_text())
    if {entry["name"]: entry["index"] for entry in selection_data["selection"]} != SELECTIONS:
        raise ValueError("declared selections differ")
    observable_defs = [(entry["name"], entry["kind"], entry["selection"]) for entry in selection_data["observable"]]
    if observable_defs != [(f"{name}_{kind}", kind, name) for name in SELECTIONS for kind in ("rg", "rmsd", "rmsf")]:
        raise ValueError("observable definitions differ")
    annotation = f"# coordinate_policy anchored-assembly-orthorhombic-v1 root_atom 0 components 3 policy_sha256 {policy_sha}"
    if report.read_text().splitlines().count(annotation) != 1:
        raise ValueError("report coordinate policy annotation differs")
    checked = {path: sha(path) for path in (attempt / "record.json", analysis / "record.json", topology, trajectory, original, capture, snap_policy, snap_selection, report)}
    masses, bonds = read_topology(topology)
    trr_header = precision.trr_precision(trajectory, 6)
    output = directory / "decoded.g96"
    run([str(gmx), "trjconv", "-f", str(trajectory), "-o", str(output), "-pbc", "none", "-novel"], stdin="0\n", json_output=False)
    steps, times, frames = read_g96(output)
    if any(np.min(np.abs(frames[:, a, 0] - frames[:, b, 0])) <= 15 for a, b in ((0, 1), (0, 2), (4, 5))):
        raise ValueError("fixture does not retain its declared boundary crossings")
    whole = np.asarray([reconstruct(frame, np.asarray([30.0] * 3)) for frame in frames])
    rows, rmsf = read_report(report)
    if np.max(np.abs(rows[:, 1] - times)) > TIME_LIMIT:
        raise ValueError("reported times differ from decoded trajectory")
    results = {}
    for number, (name, indices) in enumerate(SELECTIONS.items()):
        reference = calculate(whole, masses, indices)
        if np.max(reference["rmsd"]) <= 1e-5 or np.max(reference["rmsf"]) <= 1e-5:
            raise ValueError(f"{name} selection does not exercise sufficient non-rigid motion")
        actual = {"rg": rows[:, 2 + number * 2], "rmsd": rows[:, 3 + number * 2], "rmsf": rmsf[name]}
        differences = {key: np.abs(actual[key] - reference[key]) for key in ("rg", "rmsd", "rmsf")}
        if any(not np.isfinite(value).all() or np.max(value) > LIMIT for value in differences.values()):
            raise ValueError(f"{name} exceeds the declared observable tolerance: " + str({key: float(value.max()) for key, value in differences.items()}))
        results[name] = {"indices": indices, "reference_fit_singular_values_angstrom": reference["singular"].tolist(),
                         "maximum_reference_rmsd_angstrom": float(reference["rmsd"].max()), "maximum_reference_rmsf_angstrom": float(reference["rmsf"].max()),
                         "maximum_absolute_difference_angstrom": {key: float(value.max()) for key, value in differences.items()},
                         "absolute_differences_angstrom": {key: value.tolist() for key, value in differences.items()},
                         "observed_angstrom": {key: value.tolist() for key, value in actual.items()},
                         "reference_angstrom": {key: reference[key].tolist() for key in ("rg", "rmsd", "rmsf")}}
    if any(sha(path) != digest for path, digest in checked.items()) or any(sha(directory / name) != digest for name, digest in input_hashes.items()):
        raise ValueError("checked source or output changed during comparison")
    return {"temperature_kelvin": temperature, "status": "passed", "velocity_seed": 11, "thermostat_seed": 17,
            "frames": FRAMES, "steps": steps.tolist(), "times_ps": times.tolist(), "trr_header": trr_header,
            "topology_masses": masses.tolist(), "topology_bonds": bonds, "input_sha256": input_hashes,
            "source_record_sha256": source_sha, "analysis_record_sha256": record_sha, "capture_sha256": sha(capture),
            "trajectory_sha256": sha(trajectory), "decoded_g96_sha256": sha(output), "report_sha256": sha(report),
            "verification_digest_pins_matched": True, "commands": commands, "command_log_sha256": logs, "selections": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gumol", type=Path, required=True)
    parser.add_argument("--gmx", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, help="new directory to retain temporary artifacts")
    args = parser.parse_args()
    env = {**os.environ, **THREADS}
    for key in ("LD_PRELOAD", "LD_LIBRARY_PATH", "LD_AUDIT", "LD_DEBUG"):
        env.pop(key, None)
    gumol, gmx = args.gumol.resolve(strict=True), args.gmx.resolve(strict=True)
    gumol_hash, launcher_hash = sha(gumol), sha(gmx)
    version = subprocess.check_output([str(gmx), "--version"], env=env, text=True, stderr=subprocess.STDOUT)
    actual = Path(next(line.split(":", 1)[1].strip() for line in version.splitlines() if line.startswith("Executable:"))).resolve(strict=True)
    expected = json.loads(earlier.ENVIRONMENT.read_text())["gromacs_actual_binary_sha256"]
    library = actual.parent.parent / "lib.AVX2_256/libgromacs_d.so.9.0.0"
    if sha(actual) != expected or actual.parent.name != "bin.AVX2_256" or "Precision:           double" not in version or sha(library) != pinned.LIBRARY_SHA256:
        raise ValueError("GROMACS binary or library differs from the pinned build")
    deps = subprocess.check_output(["ldd", str(actual)], env=env, text=True)
    lines = [line.strip() for line in deps.splitlines() if line.strip().startswith("libgromacs_d.so.9 => ")]
    if len(lines) != 1 or Path(lines[0].split()[2]).resolve() != library.resolve():
        raise ValueError("GROMACS dynamic library resolution differs")
    paths = [PROTOCOL, Path(__file__).resolve(), Path(precision.__file__).resolve(), Path(pinned.__file__).resolve(), Path(earlier.__file__).resolve(), earlier.ENVIRONMENT,
             ROOT / "Cargo.toml", ROOT / "Cargo.lock", ROOT / "src/run_record/diagnostic/offline.rs", ROOT / "src/run_record/diagnostic/offline_assembly.rs",
             ROOT / "gumol-sim/src/analysis/mod.rs", ROOT / "gumol-sim/src/analysis/assembly.rs", ROOT / "gumol-sim/src/analysis/reconstruct.rs",
             ROOT / "gumol-sim/src/analysis/kabsch.rs", ROOT / "gumol-sim/src/analysis/geometry.rs", ROOT / "gumol-sim/src/output/analysis.rs", ROOT / "gumol-core/src/sys/chfl.rs"]
    hashes = {str(path.relative_to(ROOT)): sha(path) for path in paths}

    def evaluate(base):
        base.mkdir(parents=True, exist_ok=False)
        return [run_condition(gumol, gmx, base / f"{temperature}K", temperature, env) for temperature in TEMPERATURES]

    if args.work_dir:
        retained = str(args.work_dir.resolve())
        conditions = evaluate(Path(retained))
    else:
        retained = None
        with tempfile.TemporaryDirectory(prefix="gumol-v3-multiselection-") as temporary:
            conditions = evaluate(Path(temporary) / "fixture")
    if sha(gumol) != gumol_hash or sha(gmx) != launcher_hash or sha(actual) != expected or sha(library) != pinned.LIBRARY_SHA256 or any(sha(ROOT / path) != value for path, value in hashes.items()):
        raise ValueError("source or executable changed during comparison")
    record = {"schema_version": 1, "status": "passed", "purpose": "recorded version-3 non-rigid multiselection analysis with boundary-crossing assembly",
              "summary": {"conditions": len(conditions), "frames_per_condition": FRAMES, "selections_per_condition": len(SELECTIONS),
                          "maximum_absolute_difference_angstrom": {kind: max(condition["selections"][name]["maximum_absolute_difference_angstrom"][kind] for condition in conditions for name in SELECTIONS) for kind in ("rg", "rmsd", "rmsf")},
                          "minimum_per_selection_maximum_rmsf_angstrom": min(condition["selections"][name]["maximum_reference_rmsf_angstrom"] for condition in conditions for name in SELECTIONS)},
              "input_sha256": hashes, "gumol_executable_sha256": gumol_hash, "gromacs_launcher_sha256": launcher_hash,
              "gromacs_actual_binary_sha256": expected, "gromacs_library_sha256": pinned.LIBRARY_SHA256, "gromacs_version": version,
              "rustc_version": subprocess.check_output(["rustc", "--version"], text=True).strip(), "cargo_version": subprocess.check_output(["cargo", "--version"], text=True).strip(),
              "python_version": sys.version.split()[0], "numpy_version": np.__version__, "execution_environment": THREADS,
              "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
              "source_working_tree_dirty": bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip()),
              "limits": {"observable_absolute_angstrom": LIMIT, "time_absolute_ps": TIME_LIMIT, "minimum_motion_angstrom": 1e-5},
              "g96_coordinate_precision": "nine decimal places in nm; converted from recorded TRR", "temporary_artifact_directory": retained,
              "reproduction_commands": [["cargo", "build", "-p", "gumol", "--release", "--bin", "gumol"], ["python3", "research-results/20261030-sod3-cxcr4/validate_multiselection_offline_trr.py", "--gumol", "target/release/gumol", "--gmx", "PATH_TO_PINNED_GMX_D"]],
              "conditions": conditions, "limitations": "Synthetic seeded MD; GROMACS decodes the captured TRR but does not independently simulate or reconstruct it. Local digest pins are not independent authentication; no study, dynamics validation, force-field, sampling, triclinic, no-jump or periodic-SASA claim."}
    print(json.dumps(record, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
