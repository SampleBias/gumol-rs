"""Replay the two frozen-state mesh comparisons from their local trial outputs."""

import hashlib
import json
import math
import re
import sys
from array import array
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "reference-step-profile" / "profile.json"
PRIOR_SHA256 = "e32a49ea6beb55b96d3fae8669b21a33b138b88b574cdb1bddf2d1a937f1eb68"
STAGES = ("spread", "forward_fft", "convolution", "inverse_fft", "gather",
          "fft_axis_2", "fft_axis_1", "fft_axis_0")
SEQUENCES = {"physiologic": "abABBAABBA", "thermal": "baBAABBAAB"}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def medians(samples):
    return {
        "mesh_s": median(s["mesh_s"] for s in samples),
        "spread_s": median(s["stages_s"]["spread"] for s in samples),
        "gather_s": median(s["stages_s"]["gather"] for s in samples),
        "spread_plus_gather_s": median(s["stages_s"]["spread"] + s["stages_s"]["gather"]
                                       for s in samples),
        "mesh_range_s": [min(s["mesh_s"] for s in samples), max(s["mesh_s"] for s in samples)],
    }


def verify_arm(work, name, prior):
    folder = work / name
    log_bytes = (work / (name + ".log")).read_bytes()
    log = log_bytes.decode()
    sequence = SEQUENCES[name]
    require("test result: ok. 1 passed; 0 failed" in log, name + " test did not pass")
    for filename in ("cells.f64", "charges.f64", "positions.f64"):
        require(digest((folder / filename).read_bytes()) == prior["input_sha256"][filename],
                name + " differs in " + filename)
    grid = re.search(r"GRID (\[.*?\]) ALPHA (\S+)", log)
    require(grid and json.loads(grid[1]) == prior["grid"]
            and float(grid[2]) == prior["alpha_inverse_angstrom"], name + " settings differ")
    rows = re.findall(r"^SAMPLE (\d+) ([ABab]) ([\d.]+) (\[.*?\])$", log, re.M)
    require("".join(row[1] for row in rows) == sequence, name + " trial sequence differs")
    first_a = sequence.index("A")
    reference = (folder / f"sample-{first_a}-A.f64").read_bytes()
    count = prior["output_count_f64"]
    require(len(reference) == count * 8 and digest(reference) == prior["common_output_sha256"],
            name + " baseline differs from archived reciprocal outputs")
    fields = array("d")
    fields.frombytes(reference)
    if sys.byteorder != "little":
        fields.byteswap()
    require(all(map(math.isfinite, fields)), name + " nonfinite output")
    samples = []
    for expected_index, (index, mode, wall_text, stage_text) in enumerate(rows):
        require(int(index) == expected_index, name + " trial numbering differs")
        if mode.islower():
            continue
        require((folder / f"sample-{index}-{mode}.f64").read_bytes() == reference,
                f"{name} numerical mismatch in trial {index}-{mode}")
        stages = json.loads(stage_text)
        wall = float(wall_text)
        require(len(stages) == 8 and all(math.isfinite(x) and x > 0 for x in stages)
                and math.isfinite(wall) and sum(stages[:5]) <= wall
                and sum(stages[5:]) <= stages[1] + stages[3], name + " invalid timers")
        samples.append({"trial": int(index), "mode": mode, "mesh_s": wall,
                        "stages_s": dict(zip(STAGES, stages, strict=True))})
    a, b = (medians([s for s in samples if s["mode"] == mode]) for mode in "AB")
    return {
        "temperature_K": prior["checkpoint_thermostat_K"], "sequence": sequence,
        "raw_log_sha256": digest(log_bytes), "output_sha256": digest(reference),
        "equal_finite_f64_per_trial": count, "timed_trials": samples,
        "baseline_medians": a, "reuse_medians": b,
        "mesh_reduction_percent": 100 * (1 - b["mesh_s"] / a["mesh_s"]),
        "spread_plus_gather_reduction_percent":
            100 * (1 - b["spread_plus_gather_s"] / a["spread_plus_gather_s"]),
    }


def main():
    work = Path(sys.argv[1])
    data = PRIOR.read_bytes()
    require(digest(data) == PRIOR_SHA256, "archived reference record digest differs")
    prior = json.loads(data)
    patch = (HERE / "experiment.patch").read_bytes()
    require((work / "probe.patch").read_bytes() == patch, "experimental patch differs")
    report = {
        "experiment": "Reuse wrapped per-atom grid offsets for charge spread and force gather",
        "source_revision": prior["source_revision"], "patch_sha256": digest(patch),
        "earlier_reference_profile_sha256": PRIOR_SHA256, "atom_count": prior["atom_count"],
        "solver": prior["solver"], "timing": "Median of four trials per mode and checkpoint; lowercase trials are warmups. Same CPU affinity and native FFTs in both modes.",
        "backend": "local CPU only", "cloud_compute_usd": 0,
        "offset_storage_bytes": prior["atom_count"] * 3 * prior["solver"]["spline_order"] * 8,
        "arms": {arm: verify_arm(work, arm, prior["arms"][arm]) for arm in SEQUENCES},
    }
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
