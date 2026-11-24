#!/usr/bin/env python3
"""Exercise the approved primary analysis on a pinned synthetic 20 ns screen."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
import scipy
from scipy.stats import t

from phase2 import load_json, sha
from study_attempt import digest, require

ROOT = Path(__file__).resolve().parents[1]
MATRIX = ROOT / "docs/study-readiness/study-matrix-v0.1.csv"
MATRIX_PIN = "80f74969186f732d765960531404c585cc7e1268aebc4a9c7a777c869de9c5b0"
PROTOCOL = ROOT / "docs/study-readiness/phase-06-primary-protocol-v1.md"
SEEDS = {"SOD3": {"C195S": 1628409888, "R213G": 476094568},
         "CXCR4": {"R334X": 1778021640, "E343K": 1263237101}}
GATES = {"model", "sampling", "chemistry", "safety"}


def expected_cells():
    data = MATRIX.read_bytes()
    require(digest(data) == MATRIX_PIN, "approved screen matrix differs")
    rows = csv.DictReader(data.decode().splitlines())
    return {(r["protein"], r["construct"], r["temperature_K"], int(r["replicate"])): r["role"]
            for r in rows if r["stage"] == "screen"}


def sampling_diagnostics(values, spacing_ps=10.):
    series = np.asarray(values, dtype=float)
    if np.all(series == series[0]):
        return {"status": "constant", "inefficiency": None, "effective_frames": None,
                "correlation_time_ps": None}
    centered = series - math.fsum(values)/len(values)
    covariance = np.correlate(centered, centered, mode="full")[len(values)-1:]
    positive = []
    for lag in range(1, len(values)//2, 2):
        pair = float((covariance[lag] + covariance[lag+1])/covariance[0])
        if pair <= 0:
            break
        positive.append(pair)
    else:
        return _sampling_result("lag_cap", positive, len(values), spacing_ps)
    return _sampling_result("estimated", positive, len(values), spacing_ps)


def _sampling_result(status, pairs, frames, spacing):
    inefficiency = 1 + 2*math.fsum(pairs)
    return {"status": status, "positive_lag_pairs": len(pairs), "inefficiency": inefficiency,
            "effective_frames": frames/inefficiency, "correlation_time_ps": spacing*inefficiency/2}


def summarize(row):
    if row["state"] == "failed":
        require(isinstance(row.get("reason"), str) and row["reason"].strip(), "failed replica needs a reason")
        return {"status": "failed", "reason": row["reason"]}
    require(row["state"] == "complete", "unknown replica state")
    gates = row["gates"]
    require(isinstance(gates, dict) and set(gates) == GATES and all(type(v) is bool for v in gates.values()),
            "replica requires explicit model, sampling, chemistry and safety gate values")
    frames = row["frames"]
    if len(frames) != 2000:
        return {"status": "unassessable", "reason": "expected 2000 frames", "frame_count": len(frames)}
    values = []
    for i, frame in enumerate(frames, 1):
        require(isinstance(frame, list) and len(frame) == 3, "expected [step, time_ps, rmsd_angstrom]")
        step, ps, rmsd = frame
        if (type(step) is not int or step != 5000 * i or type(ps) not in (float, int)
                or not math.isfinite(ps) or not 10*i - 0.01 <= ps <= 10*i + 0.01 or type(rmsd) not in (float, int)
                or not math.isfinite(rmsd) or rmsd < 0 or (i == 1 and rmsd > 1e-9)):
            return {"status": "unassessable", "reason": "invalid frame or reference", "frame_index": i}
        values.append(rmsd)
    blocks = [math.fsum(values[i:i+400])/400 for i in range(0,2000,400)]
    mean = math.fsum(values) / len(values)
    centered = np.asarray(values) - mean
    denominator = float(centered @ centered)
    lag_one = float(centered[:-1] @ centered[1:]) / denominator if denominator else None
    failed = sorted(name for name in gates if not gates[name])
    return {"status": "unassessable" if failed else "usable", "failed_gates": failed, "frame_count": len(values),
            "mean_angstrom": mean, "block_means_angstrom": blocks, "terminal_mean_angstrom": blocks[-1],
            "lag_one_autocorrelation": lag_one, "last_minus_first_block_angstrom": blocks[-1]-blocks[0],
            "sampling_diagnostics": sampling_diagnostics(values)}


def comparison(groups, seed):
    if any(len(g) != 5 or any(r["status"] != "usable" for r in g) for g in groups):
        return {"status": "unassessable", "reason": "missing, failed or unqualified replica"}
    arms = np.array([[r["mean_angstrom"] for r in group] for group in groups], dtype=np.float64)
    contributions = arms.var(axis=1, ddof=1) / 5
    if np.any(np.all(arms == arms[:, :1], axis=1)) or not np.isfinite(contributions).all() or np.any(contributions <= 0):
        return {"status": "unassessable", "reason": "degenerate arm variance"}
    variance = float(contributions.sum())
    weights = contributions / variance
    df = 4 / float(weights @ weights)
    means = arms.mean(axis=1)
    effect = float((means[0] - means[1]) - (means[2] - means[3]))
    se = math.sqrt(variance)
    half = float(t.ppf(0.975, df)) * se
    lower, upper = effect-half, effect+half
    p = float(2*t.sf(abs(effect)/se, df))
    require(all(map(math.isfinite, (df, effect, se, lower, upper, p))), "nonfinite Welch estimate")
    generator = np.random.Generator(np.random.PCG64(seed))
    draws = np.empty(10_000)
    for i in range(len(draws)):
        hot, base, ref_hot, ref_base = (arm[generator.integers(0, 5, size=5)].mean() for arm in arms)
        draws[i] = (hot - base) - (ref_hot - ref_base)
    return {"status": "assessable", "effect_angstrom": effect, "standard_error_angstrom": se,
            "degrees_of_freedom": df, "p_raw": p, "pointwise_95_angstrom": [lower, upper],
            "half_width_angstrom": half, "bootstrap_seed": seed, "bootstrap_draws": len(draws),
            "bootstrap_95_angstrom": np.quantile(draws, [0.025,0.975], method="linear").tolist()}


def family_decision(contrasts):
    if any(c["status"] != "assessable" for c in contrasts.values()):
        return {"status": "incomplete_family", "demonstration_lead": None}
    first, second = sorted(contrasts.values(), key=lambda c: c["p_raw"])
    first["p_holm"] = min(1., 2*first["p_raw"])
    second["p_holm"] = max(first["p_holm"], second["p_raw"])
    eligible = []
    for name, c in contrasts.items():
        c["eligible_in_demonstration"] = (c["p_holm"] <= 0.05 and c["half_width_angstrom"] <= 0.5
                                          and c["pointwise_95_angstrom"][1] < 0 and c["effect_angstrom"] < 0)
        if c["eligible_in_demonstration"]:
            eligible.append(name)
    eligible.sort(key=lambda k: contrasts[k]["effect_angstrom"])
    if len(eligible) == 2:
        gap = contrasts[eligible[1]]["effect_angstrom"] - contrasts[eligible[0]]["effect_angstrom"]
        if gap <= 0.04 or math.isclose(gap, 0.04, rel_tol=0., abs_tol=1e-14):
            return {"status": "tied", "demonstration_lead": None}
    return {"status": "selected" if eligible else "none_eligible", "demonstration_lead": eligible[0] if eligible else None}


def panel(data):
    require(data["kind"] == "phase6-synthetic-screen-v1" and isinstance(data["replicas"], list),
            "expected the synthetic Phase 6 screen format")
    return aggregate(data["replicas"])


def aggregate(replicas):
    expected = expected_cells()
    measurements = {}
    for row in replicas:
        key = (row["protein"], row["construct"], row["temperature_K"], row["replicate"])
        require(type(row["replicate"]) is int and key in expected and key not in measurements,
                "unknown or duplicate replica identity")
        measurements[key] = summarize(row)
    reports = {}
    for key, role in expected.items():
        reports[key] = dict(protein=key[0], construct=key[1], temperature_K=key[2], replicate=key[3], role=role,
                            **measurements.get(key, {"status":"missing"}))
    families = {}
    for family, candidates in SEEDS.items():
        contrasts = {}
        for name, seed in candidates.items():
            arms = [[reports[family, label, temp, i] for i in range(1,6)]
                    for label in (name, "reference") for temp in ("330.00","310.15")]
            contrasts[name] = comparison(arms, seed)
        families[family] = {"contrasts": contrasts, **family_decision(contrasts)}
    return {"schema_version": 1, "kind": "phase6-synthetic-screen-result", "replicas": list(reports.values()),
            "families": families, "matrix_sha256": MATRIX_PIN, "protocol_sha256": sha(PROTOCOL),
            "implementation_sha256": sha(Path(__file__)), "numpy": np.__version__, "scipy": scipy.__version__}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--input-sha256", required=True)
    args = parser.parse_args()
    try:
        raw = args.input.read_bytes()
        require(digest(raw) == args.input_sha256, "synthetic input digest differs")
        result = panel(load_json(raw))
        result["input_sha256"] = args.input_sha256
        print(json.dumps(result, allow_nan=False))
    except (OSError, ValueError, KeyError, TypeError, OverflowError) as exc:
        print(json.dumps({"status":"error","error":str(exc)}))
        sys.exit(1)
