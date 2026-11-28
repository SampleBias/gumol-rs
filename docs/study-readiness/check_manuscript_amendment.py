"""Audit the four-construct planning matrix and rehearse its two primary comparisons."""

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import sys

from check_phase_01 import holm_two, seed_for


HERE = Path(__file__).resolve().parent
OLD_MATRIX = HERE / "study-matrix-v0.1.csv"
MATRIX = HERE / "manuscript-matrix-v1.csv"
OLD_SHA256 = "80f74969186f732d765960531404c585cc7e1268aebc4a9c7a777c869de9c5b0"
CANDIDATES = {"SOD3": "C195S", "CXCR4": "E343K"}
STREAMS = ("velocity", "thermostat")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def matrix_bytes():
    original = OLD_MATRIX.read_bytes()
    require(hashlib.sha256(original).hexdigest() == OLD_SHA256, "original matrix digest differs")
    old = list(csv.DictReader(io.StringIO(original.decode("ascii"))))
    used = {int(row[f"{stream}_seed"]) for row in old for stream in STREAMS}
    require(len(used) == 192, "expected 192 distinct historical seeds")
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=old[0].keys(), lineterminator="\n")
    writer.writeheader()
    for row in old:
        if (row["stage"], row["protein"], row["construct"]) == ("pilot", "CXCR4", "E343D"):
            row = dict(row, construct="E343K", role="candidate")
            for stream in STREAMS:
                counter = 0
                seed = seed_for(row, stream, counter)
                while seed in used:
                    counter += 1
                    seed = seed_for(row, stream, counter)
                used.add(seed)
                row[f"{stream}_seed"] = str(seed)
                row[f"{stream}_counter"] = str(counter)
        if row["construct"] in ("reference", CANDIDATES[row["protein"]]):
            writer.writerow(row)
    require(len(used) == 200, "expected eight additional stream assignments")
    return out.getvalue().encode("ascii")


def audit():
    raw = MATRIX.read_bytes()
    require(raw == matrix_bytes(), "amended matrix differs from its historical rows and seed recipe")
    rows = list(csv.DictReader(io.StringIO(raw.decode("ascii"))))
    expected = {(stage, family, construct, temperature, str(rep))
                for stage, count in (("pilot", 2), ("screen", 5))
                for family, candidate in CANDIDATES.items()
                for construct in ("reference", candidate)
                for temperature in ("310.15", "330.00") for rep in range(1, count + 1)}
    keys = [(r["stage"], r["protein"], r["construct"], r["temperature_K"], r["replicate"]) for r in rows]
    require(len(keys) == len(expected) and set(keys) == expected, "incomplete or duplicate design")
    for row in rows:
        require(row["role"] == ("reference" if row["construct"] == "reference" else "candidate")
                and row["duration_ns"] == ("1" if row["stage"] == "pilot" else "20"), "role or duration differs")
    return rows


def joint_decisions(contrasts):
    require(set(contrasts) == set(CANDIDATES), "expected both prespecified protein comparisons")
    if any(c["status"] != "assessable" for c in contrasts.values()):
        return {family: {"holm_p": None, "directional_support": None} for family in contrasts}
    adjusted = holm_two(*(contrasts[family]["p_raw"] for family in CANDIDATES))
    result = {}
    for family, probability in zip(CANDIDATES, adjusted):
        p = float(probability)
        c = contrasts[family]
        result[family] = {"holm_p": p, "directional_support": bool(
            p <= 0.05 and c["half_width_angstrom"] <= 0.5 and c["pointwise_95_angstrom"][1] < 0)}
    return result


def rehearsal(rows):
    sys.path.insert(0, str(HERE.parents[1] / "scripts"))
    import numpy
    import scipy
    from phase6_statistics import SEEDS, comparison, summarize

    # The synthetic shifts are chosen to exercise a negative interaction and an exact null.
    shifts = {"SOD3": -0.4, "CXCR4": 0.0}
    arms = {}
    for row in rows:
        if row["stage"] == "screen":
            family, construct, temp = row["protein"], row["construct"], row["temperature_K"]
            mean = 2 + (int(row["replicate"]) - 3) * 0.05
            if temp == "330.00":
                mean += 0.2
                if construct != "reference":
                    mean += shifts[family]
            frames = [[5000 * i, 10. * i, 0. if i == 1 else mean * 2000 / 1999] for i in range(1, 2001)]
            summary = summarize({"state": "complete", "frames": frames,
                                 "gates": dict(model=True, sampling=True, chemistry=True, safety=True)})
            require(summary["status"] == "usable" and math.isclose(summary["mean_angstrom"], mean),
                    "synthetic trajectory summary differs")
            arms.setdefault((family, construct, temp), []).append(summary)
    contrasts = {}
    incomplete = {}
    for family, candidate in CANDIDATES.items():
        groups = [arms[family, construct, temp] for construct in (candidate, "reference")
                  for temp in ("330.00", "310.15")]
        contrast = comparison(groups, SEEDS[family][candidate])
        contrasts[family] = contrast
        incomplete[family] = comparison([groups[0][:-1], *groups[1:]], SEEDS[family][candidate])
        require(math.isclose(contrast["effect_angstrom"], shifts[family], abs_tol=1e-12)
                and math.isclose(contrast["degrees_of_freedom"], 16.)
                and math.isclose(contrast["standard_error_angstrom"], math.sqrt(0.005)),
                "Welch result differs from the analytic fixture")
    joint = joint_decisions(contrasts)
    require(math.isclose(joint["SOD3"]["holm_p"], 2 * contrasts["SOD3"]["p_raw"])
            and joint["SOD3"]["directional_support"] and not joint["CXCR4"]["directional_support"]
            and math.isclose(joint["CXCR4"]["holm_p"], 1.), "synthetic two-contrast decision differs")
    for family, partial in incomplete.items():
        decisions = joint_decisions({**contrasts, family: partial})
        require(all(v["holm_p"] is None for v in decisions.values()),
                "a missing replica must withhold the joint decision")
    return {"evidence": "synthetic arithmetic and frame handling only", "numpy": numpy.__version__,
            "scipy": scipy.__version__, "contrasts": contrasts, "two_contrast_decisions": joint}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("emit-matrix", "audit", "rehearse"))
    operation = parser.parse_args().operation
    if operation == "emit-matrix":
        sys.stdout.buffer.write(matrix_bytes())
    else:
        rows = audit()
        result = {"matrix_sha256": hashlib.sha256(MATRIX.read_bytes()).hexdigest(),
                  "runs": len(rows), "distinct_stream_seeds": len({r[f"{s}_seed"] for r in rows for s in STREAMS})}
        if operation == "rehearse":
            result.update(rehearsal(rows))
        print(json.dumps(result, indent=2, allow_nan=False))
