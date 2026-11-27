"""Compare the three 32-step RTX control streams against independently retained hashes."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[5] / "scripts"))
from phase2 import load_json
from study_attempt import canonical, read, require, sha
from study_backup import verify_backup


def samples(path, first, last):
    rows = [load_json(line) for line in path.read_text().splitlines()]
    require([r["step"] for r in rows] == list(range(first, last + 1)), "sample steps differ")
    for channel in ("pair", "coulomb"):
        previous = 0
        for row in rows:
            count, fallback, error = row["device"][channel]
            require(type(count) is int and count > previous and fallback == error == 0,
                    "invalid strict device counters")
            previous = count
    return rows


def differences(expected, actual, prefix=()):
    if isinstance(expected, dict) and isinstance(actual, dict) and expected.keys() == actual.keys():
        for key in sorted(expected):
            yield from differences(expected[key], actual[key], (*prefix, key))
    elif canonical(expected) != canonical(actual):
        yield {"field": ".".join(prefix), "expected": expected, "actual": actual}


def compare(backup, terminal, direct, direct_pin, continued, continued_pin):
    proof = verify_backup(backup, terminal)
    require(proof["run_complete"] and proof["end"] == 32 and proof["segments"] == 2,
            "expected a complete two-segment control")
    require(sha(direct) == direct_pin and sha(continued) == continued_pin, "sample digest mismatch")
    first, second = backup / "segment-1", backup / "segment-2"
    spec = read(first / "spec.json")
    require(spec["backend"] == "strict-gpu" and spec["target_host"] == "rtx-pro-6000"
            and spec["ensemble"] == "npt" and spec["protein"] == "CXCR4_reference"
            and spec["temperature_k"] in (310.15, 330.0), "unexpected study specification")
    split = samples(first / "samples.jsonl", 1, 16) + samples(second / "samples.jsonl", 17, 32)
    whole = samples(direct, 1, 32)
    restored = samples(continued, 17, 32)
    physical = []
    for reference, observed in zip(whole, split, strict=True):
        # The split starts a fresh GPU counter sequence at step 17.
        ref = {k: v for k, v in reference.items() if k != "device"}
        obs = {k: v for k, v in observed.items() if k != "device"}
        physical.extend({"step": reference["step"], **d} for d in differences(ref, obs))
    continuation = [{"step": a["step"], **d} for a, b in zip(split[16:], restored, strict=True)
                    for d in differences(a, b)]
    identical_bytes = sha(second / "samples.jsonl") == continued_pin
    return {"terminal_sha256": terminal, "uninterrupted_sha256": direct_pin,
            "continued_sha256": continued_pin, "target_k": spec["temperature_k"],
            "uninterrupted_vs_split_steps": 32, "uninterrupted_vs_split_physical_differences": physical,
            "split_vs_restored_steps": 16, "split_vs_restored_differences": continuation,
            "split_vs_restored_sample_bytes_identical": identical_bytes,
            "passed_sample_comparison": not physical and not continuation and identical_bytes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("backup", "uninterrupted", "continued"):
        parser.add_argument(name, type=Path)
    for name in ("terminal", "uninterrupted", "continued"):
        parser.add_argument(f"--{name}-sha256", required=True)
    args = parser.parse_args()
    result = compare(args.backup, args.terminal_sha256, args.uninterrupted,
                     args.uninterrupted_sha256, args.continued, args.continued_sha256)
    print(json.dumps(result, indent=2, allow_nan=False))
    sys.exit(0 if result["passed_sample_comparison"] else 1)
