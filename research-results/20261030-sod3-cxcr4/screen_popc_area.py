#!/usr/bin/env python3
"""Calculate the approved POPC area numeric screen from supplied cell vectors.

This does not verify the input trajectories or establish membrane readiness.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

T_975_DF4 = 2.7764451051977987


def number(value, name):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"{name} must be finite and numeric")
    return float(value)


def vector(value, name):
    if not isinstance(value, list) or len(value) != 3:
        raise ValueError(f"{name} must have three components")
    return [number(x, name) for x in value]


def area_per_lipid(a, b, lipid_count):
    if type(lipid_count) is not int or lipid_count <= 0:
        raise ValueError("lipid count must be a positive integer")
    a, b = vector(a, "a_angstrom"), vector(b, "b_angstrom")
    cross = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
    area = math.hypot(*cross)
    if not math.isfinite(area) or area <= 0:
        raise ValueError("in-plane cell vectors are degenerate or non-finite")
    result = 2.0 * area / lipid_count
    if not math.isfinite(result) or result <= 0:
        raise ValueError("invalid area per lipid")
    return result


def screen(manifest):
    if not isinstance(manifest, dict) or set(manifest) != {"schema_version", "temperature_k", "leaflet_lipid_counts", "replicas"} or type(manifest["schema_version"]) is not int or manifest["schema_version"] != 1:
        raise ValueError("unexpected manifest schema")
    if number(manifest["temperature_k"], "temperature_k") != 303.15:
        raise ValueError("this screen requires 303.15 K")
    counts = manifest["leaflet_lipid_counts"]
    if not isinstance(counts, list) or len(counts) != 2 or any(type(x) is not int or x <= 0 for x in counts) or counts[0] != counts[1]:
        raise ValueError("expected equal positive integer leaflet counts")
    lipid_count = sum(counts)
    replicas = manifest["replicas"]
    if not isinstance(replicas, list) or len(replicas) != 5:
        raise ValueError("exactly five replicas are required")
    ids, seeds, summaries = set(), set(), []
    for replica in replicas:
        if not isinstance(replica, dict) or set(replica) != {"id", "seed", "equilibration_end_ps", "frames"}:
            raise ValueError("unexpected replica schema")
        identity, seed = replica["id"], replica["seed"]
        if not isinstance(identity, str) or not identity.strip() or identity != identity.strip() or identity in ids:
            raise ValueError("replica IDs must be unique nonempty strings")
        if type(seed) is not int or seed <= 0 or seed in seeds:
            raise ValueError("replica seeds must be unique positive integers")
        ids.add(identity)
        seeds.add(seed)
        equilibration_end = number(replica["equilibration_end_ps"], "equilibration_end_ps")
        frames = replica["frames"]
        if equilibration_end < 0 or not isinstance(frames, list) or len(frames) < 2:
            raise ValueError("invalid equilibration time or insufficient frames")
        times, areas = [], []
        for frame in frames:
            if not isinstance(frame, dict) or set(frame) != {"time_ps", "a_angstrom", "b_angstrom"}:
                raise ValueError("unexpected frame schema")
            times.append(number(frame["time_ps"], "time_ps"))
            areas.append(area_per_lipid(frame["a_angstrom"], frame["b_angstrom"], lipid_count))
        if times[0] < equilibration_end or times[-1] - times[0] < 50000.0:
            raise ValueError("analyzed frames must span at least 50 ns after declared equilibration")
        cadence = times[1] - times[0]
        if cadence <= 0 or any(abs((b - a) - cadence) > max(1e-9, cadence * 1e-8) for a, b in zip(times, times[1:])):
            raise ValueError("frame times must be strictly increasing and evenly spaced")
        mean = math.fsum(areas) / len(areas)
        if not math.isfinite(mean):
            raise ValueError("non-finite replica area")
        summaries.append({"id": identity, "seed": seed, "frame_count": len(frames),
                          "start_ps": times[0], "end_ps": times[-1], "cadence_ps": cadence,
                          "mean_area_angstrom2": mean})
    means = [x["mean_area_angstrom2"] for x in summaries]
    center = math.fsum(means) / 5.0
    sample_variance = math.fsum((x - center) ** 2 for x in means) / 4.0
    half_width = T_975_DF4 * math.sqrt(sample_variance / 5.0)
    lower, upper = center - half_width, center + half_width
    if not all(math.isfinite(x) for x in (center, sample_variance, half_width, lower, upper)):
        raise ValueError("non-finite interval")
    passed = 60.0 <= center <= 73.0 and lower >= 60.0 and upper <= 73.0 and half_width <= 2.0
    return {"schema_version": 1, "numeric_screen": "passed" if passed else "failed", "temperature_k": 303.15,
            "lipid_count": lipid_count, "replicas": summaries, "mean_area_angstrom2": center,
            "interval_95_angstrom2": [lower, upper], "interval_half_width_angstrom2": half_width,
            "t_critical_df4": T_975_DF4, "study_gate": "not evaluated",
            "limitations": "Caller-supplied vectors and metadata are not authenticated; equilibration, topology, hydration, independence, sampling validity, membrane thickness, WALP23 and production readiness are not verified."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    args = parser.parse_args()
    raw = args.manifest.read_bytes()
    result = screen(json.loads(raw))
    result["manifest_sha256"] = hashlib.sha256(raw).hexdigest()
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
