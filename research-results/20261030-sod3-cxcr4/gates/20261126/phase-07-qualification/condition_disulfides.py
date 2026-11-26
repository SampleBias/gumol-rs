"""Condition Cys107–Cys189 side chains in a pinned, reduced SOD3 comparator."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
GATES = HERE.parents[1]
sys.path.insert(0, str(GATES / "20261124/phase-06-analysis"))
import check_sod3_imaging as imaging
from check_primary import rows, sha
from study_attempt import require


def patch_restart(original, indices, points):
    lines = original.splitlines(keepends=True)
    for atom, xyz in zip(indices, points, strict=True):
        for axis, value in enumerate(xyz):
            line, column = divmod(3 * atom + axis, 6)
            start = 12 * column
            field = f"{value:12.7f}".encode()
            require(len(field) == 12 and np.isfinite(value), "invalid Amber coordinate")
            record = lines[line + 2]
            lines[line + 2] = record[:start] + field + record[start + 12:]
    return b"".join(lines)


def minimize(topology, original, box, mobile):
    import openmm as mm
    from openmm import app, unit

    amber = app.AmberPrmtopFile(str(topology))
    system = amber.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer,
                                constraints=None, rigidWater=False, removeCMMotion=False)
    nonbonded = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    nonbonded.setUseDispersionCorrection(False)
    nonbonded.setEwaldErrorTolerance(1e-5)
    fixed = np.ones(len(original), dtype=bool)
    fixed[mobile] = False
    for atom in np.flatnonzero(fixed):
        system.setParticleMass(int(atom), 0.0)
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("CPU"),
                         {"Threads": "2", "DeterministicForces": "true"})
    context.setPeriodicBoxVectors(*(np.diag(box) * unit.angstrom))
    context.setPositions(original * unit.angstrom)

    def measure():
        state = context.getState(getForces=True, getEnergy=True)
        forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
        return {"energy_kJ_mol": state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
                "mobile_max_force_kJ_mol_nm": float(np.linalg.norm(forces[mobile], axis=1).max())}

    before = measure()
    mm.LocalEnergyMinimizer.minimize(context, tolerance=0.02, maxIterations=150)
    after = context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    require(np.max(np.abs(after[fixed] - original[fixed])) < 1e-7, "fixed atom moved")
    saved = np.round(after[mobile], 7)
    reloaded = original.copy()
    reloaded[mobile] = saved
    context.setPositions(reloaded * unit.angstrom)
    return saved, {"openmm": mm.__version__, "before": before, "after": measure()}


def condition(label, work, reader, replay):
    package = imaging.PANEL / label
    sources = json.loads(imaging.CLOSEOUT.read_bytes())["sod3_static"]
    case = sources["cases"][label]
    expected = case["files_sha256"]
    solute = (package / "solute-atoms.tsv").read_bytes()
    original = (package / "solvent-relaxed.inpcrd").read_bytes()
    topology = package / "system.prmtop"
    relaxation = json.loads(imaging.RELAXATION.read_bytes())[label]
    require(sha(original) == expected["solvent-relaxed.inpcrd"]
            and sha(topology.read_bytes()) == expected["system.prmtop"]
            and sha(solute) == relaxation["input_sha256"]["solute-atoms.tsv"], "model identity differs")
    sizes = imaging.dimer_sizes(topology)
    xyz, box = imaging.coordinates(package / "solvent-relaxed.inpcrd", case["atoms"])
    failed = imaging.rejected_bonds(topology, xyz, box, sum(sizes), solute)
    atoms = [(r["chain"], r["mature_or_hetero"], r["atom"], int(r["amber_index"]) - 1)
             for r in rows(solute) if r["chain"] in ("B", "C") and r["mature_or_hetero"] in ("107", "189")
             and r["template"] == "CYX" and r["atom"] in ("CB", "HB2", "HB3", "SG")]
    require(len(atoms) == len({r[:3] for r in atoms}) == 16, "incomplete disulfide mapping")
    mobile = [r[-1] for r in atoms]
    work.mkdir()
    if replay:
        receipt = json.loads(replay.read_bytes())
        require(receipt["construct"] == label and receipt["initial_sha256"] == sha(original)
                and receipt["topology_sha256"] == expected["system.prmtop"]
                and receipt["mobile_amber_indices"] == [i + 1 for i in mobile], "patch identity differs")
        saved = np.asarray(receipt["mobile_positions_A"], dtype=float)
        measurements = None
    else:
        saved, measurements = minimize(topology, xyz, box, mobile)
    require(saved.shape == (len(mobile), 3) and np.isfinite(saved).all(), "invalid side-chain coordinates")
    encoded = patch_restart(original, mobile, saved)
    if replay:
        require(sha(encoded) == receipt["conditioned_sha256"], "replayed coordinate digest differs")
    output = work / "system.inpcrd"
    output.write_bytes(encoded)
    positions, new_box = imaging.coordinates(output, case["atoms"])
    expected_points = xyz.copy()
    expected_points[mobile] = saved
    require(np.array_equal(positions, expected_points) and np.array_equal(box, new_box), "Amber readback differs")
    selection = imaging.SELECTION.read_bytes()
    require(sha(selection) == sources["source_selection_sha256"], "selection source differs")
    core = [r for r in rows(selection) if r["selection"] == "core_backbone"]
    ids, anchors = imaging.selected_core(label, solute, core, sizes)
    selection = "".join(f"{i}\n" for i in ids).encode()
    require(sha(selection) == case["selection_sha256"], "ordered selection differs")
    (work / "system.prmtop").symlink_to(topology.resolve())
    (work / "selections").write_bytes(selection)
    (work / "anchors.json").write_text(json.dumps(anchors))
    (work / "attempt.json").write_text('{"start":0,"end":1}')
    imaging.write_frame(work / "segment.trr", positions, 1, np.diag(box))
    frame = imaging.read_frames([reader, "1", "1", "--sod3-anchors", work / "anchors.json", work])
    require(frame["max_bond_angstrom"] == 2.5 and len(frame["frames"]) == 1
            and frame["atoms"] == case["atoms"] and frame["selected_atoms"] == 2624
            and frame["frames"][0]["rmsd_angstrom"] < 1e-4, "static reader failed")
    bonds = []
    for bond in failed:
        i, j = (n - 1 for n in bond["amber_atoms"])
        delta = positions[i] - positions[j]
        length = float(np.linalg.norm(delta - box * np.rint(delta / box)))
        bonds.append({"chain": bond["identities"][0][0], "before_A": bond["length_angstrom"], "after_A": length})
    require(all(b["after_A"] < 2.5 for b in bonds), "disulfide length exceeds imaging guard")
    if measurements:
        first, last = measurements["before"], measurements["after"]
        require(last["energy_kJ_mol"] < first["energy_kJ_mol"] and last["mobile_max_force_kJ_mol_nm"] < 100,
                f"energy or mobile-force screen failed: {measurements}")
    return {"construct": label, "initial_sha256": sha(original), "topology_sha256": expected["system.prmtop"],
            "conditioned_sha256": sha(encoded), "mobile_amber_indices": [i + 1 for i in mobile],
            "mobile_positions_A": saved.tolist(), "disulfides": bonds, "measurements": measurements,
            "reader_sha256": sha(reader.read_bytes()), "native_frame": frame, "qualified_pilot": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("construct", choices=imaging.LABELS)
    parser.add_argument("new_directory", type=Path)
    parser.add_argument("--reader", type=Path, required=True)
    parser.add_argument("--replay", type=Path, help="reconstruct and verify an archived coordinate patch")
    args = parser.parse_args()
    result = condition(args.construct, args.new_directory, args.reader.resolve(strict=True), args.replay)
    print(json.dumps(result, indent=2, allow_nan=False))
