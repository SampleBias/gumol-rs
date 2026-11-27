"""Cross-check both local I/O receipts against the matrix, model inventories and each other."""
import csv
import hashlib
import json
import math
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
GATES = HERE.parents[1]


def load(path):
    return json.loads(path.read_bytes())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_panel():
    matrix = ROOT / "docs/study-readiness/study-matrix-v0.1.csv"
    sod3_path = GATES / "20261124/phase-05-recovery/local-closeout.json"
    membrane_path = GATES / "20261122/phase-04-cxcr4/membranes/panel-readback.json"
    sod3 = load(sod3_path)["sod3_static"]["cases"]
    membranes = load(membrane_path)["models"]
    expected = {}
    with matrix.open() as stream:
        for row in csv.DictReader(stream):
            if row["stage"] != "pilot":
                continue
            name = f'{row["protein"]}_{row["construct"]}'
            key = (name, float(row["temperature_K"]), int(row["replicate"]))
            if row["protein"] == "SOD3":
                atoms = sod3[name if row["construct"] == "reference" else name + "_mature"]["atoms"]
            else:
                atoms = membranes[f"{name}-41001"]["amber_readback"]["system_atoms"]
                require(atoms == membranes[f"{name}-41002"]["amber_readback"]["system_atoms"], name)
            frames = int(row["duration_ns"]) * 100
            require(key not in expected, f"duplicate matrix row {key}")
            expected[key] = (atoms, frames, frames * (120 + 24 * atoms), frames * 6 * atoms)

    frames_total, bytes_total, components = (sum(row[i] for row in expected.values()) for i in (1, 2, 3))
    digests = []
    for filename in ("pilot-io-first.json", "pilot-io-verified.json"):
        receipt = load(HERE / filename)
        require({ROOT / source["path"] for source in receipt["sources"]} == {matrix, sod3_path, membrane_path},
                "planning inputs differ")
        for source in receipt["sources"]:
            require(hashlib.sha256((ROOT / source["path"]).read_bytes()).hexdigest() == source["sha256"],
                    f'planning input changed: {source["path"]}')
        io = receipt["pilot_io"]
        observed = {}
        for trial in io["trials"]:
            key = (trial["construct"], trial["temperature_K"], trial["replica"])
            atoms, frames, size, trial_components = expected[key]
            require(key not in observed, f"duplicate receipt {key}")
            require((trial["atoms"], trial["frames_verified"], trial["trajectory_bytes"]) == (atoms, frames, size),
                    f"measured layout differs for {key}")
            if filename == "pilot-io-verified.json":
                require(trial["phase_space_components_verified"] == trial_components, f"component coverage differs for {key}")
            for field in ("generate_write_sync_seconds", "backup_copy_hash_sync_seconds", "restore_copy_hash_sync_seconds",
                          "restored_hash_and_frame_readback_seconds"):
                require(math.isfinite(trial[field]) and trial[field] > 0, f"invalid timing for {key}")
            require(re.fullmatch("[0-9a-f]{64}", trial["sha256"]), f"invalid digest for {key}")
            observed[key] = trial["sha256"]
        require(observed.keys() == expected.keys() and io["replicas"] == len(expected), "replica coverage differs")
        require(len(set(observed.values())) == len(expected), "distinct fixture streams produced duplicate digests")
        require(io["planned_minus_measured_bytes"] == 0 and receipt["pilot"]["trr_bytes"] == io["trajectory_bytes"],
                "planner total differs from measurement")
        require((io["frames_verified"], io["trajectory_bytes"]) == (frames_total, bytes_total), "panel totals differ")
        if filename == "pilot-io-verified.json":
            require(io["phase_space_components_verified"] == components, "panel component count differs")
        digests.append(observed)
    require(digests[0] == digests[1], "repeated generation differs")
    return {"replicas": len(expected), "frames": frames_total, "bytes_per_copy": bytes_total,
            "restored_components_verified": components, "repeated_file_digests_matching": len(expected)}


def check_water():
    prior = load(GATES / "20261126/phase-07-qualification/water-cadence-control.json")
    repeat = load(HERE / "water-repeat.json")
    fixture = ROOT / "tests/data/phase5-recovery/water.tar.xz"
    require(hashlib.sha256(fixture.read_bytes()).hexdigest() == repeat["fixture_sha256"] == prior["artifacts"]["fixture"],
            "water fixture differs")
    for key in ("coordinate_sha256", "protein", "backend", "temperature_k"):
        require(repeat[key] == prior[key], f"water control differs for {key}")
    old, new = prior["monitor"], repeat["monitor"]
    require(old["diagnostics"] == new["diagnostics"], "water monitoring differs from archived control")
    require([(i["start"], i["end"], i["host_threads"]) for i in repeat["intervals"]]
            == [(0, 5000, 1), (5000, 10000, 1)], "unexpected water intervals or thread count")
    coverage = new["pilot_schedule"]
    prefix = repeat["prefix_control"]
    require(not prefix["backup"]["run_complete"] and prefix["pilot_schedule"]["observed_frames"] == 1
            and not prefix["pilot_schedule"]["covers_full_pilot_schedule"], "partial control classified incorrectly")
    require(new["backup"]["run_complete"] and coverage["observed_duration_fs"] == 20_000
            and coverage["observed_frames"] == 2 and coverage["observed_frame_spacing_fs"] == 10_000
            and not coverage["matches_planned_schedule"] and not coverage["covers_full_pilot_schedule"]
            and new["qualified_study_pilot"] is False, "short control classified incorrectly")
    old_wall, new_wall = old["summed_worker_wall_seconds"], new["summed_worker_wall_seconds"]
    checks = repeat["restored_vs_continuous"]
    require(set(checks) == {"samples.jsonl", "segment.trr", "checkpoint.json"}
            and all(pair["restored_sha256"] == pair["continuous_sha256"] for pair in checks.values()),
            "continuous water control differs")
    return {"water_steps": new["diagnostics"]["steps"], "water_frames": coverage["observed_frames"],
            "previous_worker_seconds": old_wall, "repeat_worker_seconds": new_wall,
            "observed_wall_time_change_percent": 100 * (new_wall / old_wall - 1)}


if __name__ == "__main__":
    print(json.dumps({"pilot_io": check_panel(), "cpu_water": check_water()}, indent=2))
