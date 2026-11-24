"""Exercise the fixed-cell SOD3 primary reader on static inputs and synthetic TRRs."""
import argparse
from collections import Counter
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

from check_primary import GATES, HERE, SOD, reference_rmsd, rows, sha

ROOT = GATES.parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from study_attempt import require
from test_phase6_core import write_frame

PANEL = ROOT / "dev_archive/generated/phase-03-sod3/20261120-reduced"
CLOSEOUT = HERE.parent / "phase-05-recovery/local-closeout.json"
SELECTION = SOD / "atom-selections.tsv"
RELAXATION = SOD / "solvent-relaxation.json"
PROTOCOL = ROOT / "docs/study-readiness/phase-06-sod3-imaging-v1.md"
SYNTHETIC_PROTOCOL = ROOT / "docs/study-readiness/phase-06-sod3-synthetic-control-v1.md"
LABELS = ("SOD3_reference", "SOD3_C195S_mature", "SOD3_R213G_mature", "SOD3_N180A_R186A_mature")


def dimer_sizes(topology):
    with topology.open() as stream:
        for line in stream:
            if line.strip() == "%FLAG ATOMS_PER_MOLECULE":
                require(next(stream).strip() == "%FORMAT(10I8)", "unexpected Amber molecule format")
                first = next(stream)
                return int(first[:8]), int(first[8:16])
    raise ValueError("missing Amber molecule sizes")


def coordinates(path, count):
    with path.open("rb") as stream:
        stream.readline()
        require(int(stream.readline()) == count, "coordinate atom count mismatch")
        values = np.frombuffer(b"".join(stream.read().splitlines()), dtype="S12").astype(float)
    require(len(values) == 3*count + 6 and np.isfinite(values).all()
            and np.array_equal(values[-3:], [90., 90., 90.]) and (values[-6:-3] > 0).all(),
            "expected static orthorhombic coordinates")
    return values[:-6].reshape(count, 3), values[-6:-3]


def rejected_bonds(topology, points, box, protein_atoms, solute):
    # Amber bond records store both zero-based atom offsets multiplied by three.
    values = []
    active = False
    with topology.open() as stream:
        for line in stream:
            if line.startswith("%FLAG "):
                active = line.strip() in ("%FLAG BONDS_INC_HYDROGEN", "%FLAG BONDS_WITHOUT_HYDROGEN")
            elif active and not line.startswith("%"):
                values.extend(map(int, line.split()))
    bonds = np.asarray(values).reshape(-1, 3)[:, :2] // 3
    bonds = bonds[(bonds < protein_atoms).all(axis=1)]
    delta = points[bonds[:, 0]] - points[bonds[:, 1]]
    lengths = np.linalg.norm(delta - box * np.rint(delta / box), axis=1)
    names = {int(r["amber_index"]): (r["chain"], r["mature_or_hetero"], r["atom"]) for r in rows(solute)}
    failed = []
    for i in np.flatnonzero((lengths >= 2.5) | (lengths <= 0.)):
        pair = sorted(int(j)+1 for j in bonds[i])
        failed.append({"amber_atoms": pair, "identities": [names[j] for j in pair],
                       "length_angstrom": float(lengths[i])})
    expected = [((c, "107", "SG"), (c, "189", "SG")) for c in "BC"]
    require(sorted(tuple(b["identities"]) for b in failed) == expected,
            "original bond audit differs from the recorded failure")
    return failed


def selected_core(label, solute, core, sizes):
    atom_map = {(r["chain"], r["mature_or_hetero"], r["atom"]): int(r["amber_index"])
                for r in rows(solute)}
    ids = []
    keys = {}
    for row in core:
        chain, pos, atom = row["chain"], row["mature_or_hetero"], row["atom"]
        key = (chain, pos, atom)
        amber = int(row[label])
        require(key not in keys and atom_map[key] == amber, "core atom identity mismatch")
        lo, hi = (0, sizes[0]) if chain in ("A", "D") else (sizes[0], sum(sizes))
        require(lo < amber <= hi, "chain outside declared Amber dimer")
        keys[key] = amber
        ids.append(amber)
    require(Counter(k[0] for k in keys) == dict.fromkeys("ABCD", 656)
            and len(set(ids)) == 2624, "incomplete tetramer core")
    anchors = {"a193_b101": [keys["A", "193", "CA"], keys["B", "101", "CA"]],
               "d193_c157": [keys["D", "193", "CA"], keys["C", "157", "CA"]]}
    return ids, anchors


def wrapped_frame(points, box, sizes):
    images = np.floor(points / box)
    for group in (images[:sizes[0]], images[sizes[0]:sum(sizes)]):
        require(np.any(np.ptp(group, axis=0) > 0), "control must split atoms across a boundary")
    result = np.remainder(points, box)
    result[:sizes[0]] += box * [1, -1, 0]
    result[sizes[0]:sum(sizes)] += box * [-1, 0, 1]
    return result


def read_frames(args, expected_error=None):
    proc = subprocess.run(args, capture_output=True, text=True)
    if expected_error is not None:
        require(proc.returncode != 0 and not proc.stdout and expected_error in proc.stderr,
                f"expected rejection {expected_error!r}, got {proc.returncode} {proc.stderr}")
        return expected_error
    require(proc.returncode == 0, proc.stderr.strip() or "RMSD reader failed")
    return json.loads(proc.stdout)


def check_case(reader, package, work, receipt, solute_pin, core):
    label = package.name
    work.mkdir()
    # Hash the staged copies so the reader consumes the same bytes we verified.
    for name, dest in (("system.prmtop", "system.prmtop"), ("solvent-relaxed.inpcrd", "system.inpcrd")):
        shutil.copyfile(package / name, work / dest)
        require(sha((work / dest).read_bytes()) == receipt["files_sha256"][name], f"{label} {name} changed")
    solute = (package / "solute-atoms.tsv").read_bytes()
    require(sha(solute) == solute_pin, "solute atom map changed")
    sizes = dimer_sizes(work / "system.prmtop")
    count = receipt["atoms"]
    ids, anchors = selected_core(label, solute, core, sizes)
    selection = "".join(f"{atom}\n" for atom in ids).encode()
    require(sha(selection) == receipt["selection_sha256"], "ordered selection changed")
    (work / "selections").write_bytes(selection)
    (work / "anchors.json").write_text(json.dumps(anchors))
    points, box = coordinates(work / "system.inpcrd", count)
    commands = [reader, "1", "1", "--sod3-anchors", work / "anchors.json"]
    (work / "attempt.json").write_text('{"start":0,"end":1}')
    static_trr = work / "segment.trr"
    write_frame(static_trr, points, 1, np.diag(box))
    static = {"status": "rejected", "trr_sha256": sha(static_trr.read_bytes()),
              "reason": read_frames([*commands, work], "bond is degenerate or exceeds the declared maximum"),
              "out_of_bounds_bonds": rejected_bonds(work / "system.prmtop", points, box, sum(sizes), solute)}
    points[:sum(sizes)] *= 0.8
    indices = np.asarray(ids) - 1
    fixed = points[indices]
    moved = points.copy()
    moved[sizes[0]:sum(sizes), 0] += 1.
    segments = [work, work / "wrapped", work / "moved"]
    trr_pins = []
    for step, segment in enumerate(segments, 1):
        segment.mkdir(exist_ok=True)
        (segment / "attempt.json").write_text(json.dumps({"start": step-1, "end": step}))
        frame = points if step == 1 else wrapped_frame(points if step == 2 else moved, box, sizes)
        trr = segment / "segment.trr"
        write_frame(trr, frame, step, np.diag(box))
        trr_pins.append(sha(trr.read_bytes()))
    result = read_frames([*commands, *segments])
    assembly = result["assembly"]
    require(assembly["dimer_amber_ranges_inclusive"] == [[1, sizes[0]], [sizes[0]+1, sum(sizes)]]
            and all(assembly[k] == v for k, v in anchors.items()) and assembly["max_link_angstrom"] == 12.
            and result["max_bond_angstrom"] == 2.5 and result["atoms"] == count
            and result["selected_atoms"] == len(ids), "native topology or imaging policy differs")
    require(len(result["frames"]) == 3, "missing control frames")
    comparisons = []
    for step, (sample, expected) in enumerate(zip(result["frames"], (fixed, fixed, moved[indices])), 1):
        ref = reference_rmsd(fixed, expected)
        measured = sample["rmsd_angstrom"]
        error = abs(measured-ref)
        require(sample["step"] == step and abs(sample["time_ps"]-step/1000) < 1e-8
                and np.isfinite(error) and error <= 0.01, "RMSD or frame identity differs")
        require(measured < 0.0001 if step <= 2 else measured > 0.05, "motion control failed")
        comparisons.append({"step": step, "time_ps": sample["time_ps"], "native_angstrom": measured, "reference_angstrom": ref,
                            "absolute_error_angstrom": error, "synthetic_trr_sha256": trr_pins[step-1]})

    moved[sizes[0]:sum(sizes), 0] += 29.
    write_frame(segments[-1] / "segment.trr", wrapped_frame(moved, box, sizes), 3, np.diag(box))
    distant = read_frames([*commands, *segments], "assembly link is degenerate or exceeds its declared maximum")
    (work / "selections").write_text("\n".join(map(str, [count, *ids[1:]])))
    off_member = read_frames([*commands, work], "SOD3 selection must cover the two declared dimers equally")
    return {"atoms": count, "selected_atoms": len(ids), "assembly": assembly, "original_static": static,
            "synthetic_dimer_coordinate_scale": 0.8, "synthetic_frames": comparisons,
            "negative_controls": [distant, off_member], "selection_sha256": sha(selection),
            "solute_map_sha256": solute_pin, "topology_sha256": receipt["files_sha256"]["system.prmtop"],
            "coordinates_sha256": receipt["files_sha256"]["solvent-relaxed.inpcrd"]}


def check(reader, panel):
    reader = reader.resolve(strict=True)
    reader_pin = sha(reader.read_bytes())
    closeout = json.loads(CLOSEOUT.read_bytes())["sod3_static"]
    source = SELECTION.read_bytes()
    require(sha(source) == closeout["source_selection_sha256"], "selection source differs")
    core = [row for row in rows(source) if row["selection"] == "core_backbone"]
    relaxation = json.loads(RELAXATION.read_bytes())
    require(set(closeout["cases"]) == set(LABELS), "unexpected SOD3 panel")
    cases = {}
    for label in LABELS:
        with tempfile.TemporaryDirectory() as tmp:
            cases[label] = check_case(reader, panel / label, Path(tmp) / label, closeout["cases"][label],
                                      relaxation[label]["input_sha256"]["solute-atoms.tsv"], core)
    require(sha(reader.read_bytes()) == reader_pin, "coordinate reader changed during the checks")
    sources = [PROTOCOL, SYNTHETIC_PROTOCOL, CLOSEOUT, SELECTION, RELAXATION, Path(__file__), HERE / "check_primary.py",
               ROOT / "scripts/test_phase6_core.py", ROOT / "scripts/study_attempt.py",
               ROOT / "examples/study_core_rmsd.rs", ROOT / "gumol-sim/src/analysis/assembly.rs",
               ROOT / "gumol-sim/src/analysis/reconstruct.rs"]
    return {"schema_version": 1, "kind": "sod3-static-and-synthetic-imaging", "screen_eligible": False,
            "production_replicas": 0, "numpy": np.__version__, "reader_sha256": reader_pin, "cases": cases,
            "sources_sha256": {str(path.relative_to(ROOT)): sha(path.read_bytes()) for path in sources}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reader", type=Path, required=True)
    parser.add_argument("--panel", type=Path, default=PANEL)
    args = parser.parse_args()
    print(json.dumps(check(args.reader, args.panel), indent=2, allow_nan=False))
