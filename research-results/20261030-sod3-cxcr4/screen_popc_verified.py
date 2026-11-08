#!/usr/bin/env python3
"""Build a POPC numeric-screen input from externally pinned cell exports.

Export JSON is not authenticated; this checks bytes and consistency only.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

from screen_popc_area import screen

MAX_EXPORT_BYTES = 128 * 1024 * 1024


def unique_object(pairs):
    value = {}
    for key, item in pairs:
        if key in value:
            raise ValueError(f"duplicate JSON key: {key}")
        value[key] = item
    return value


def digest(value, name):
    if not isinstance(value, str) or len(value) != 64 or any(c not in "0123456789abcdef" for c in value):
        raise ValueError(f"{name} must be a lowercase SHA-256 digest")
    return value


def read_export(path, expected):
    digest(expected, "cell export digest")
    with path.open("rb") as file:
        raw = file.read(MAX_EXPORT_BYTES + 1)
    if len(raw) > MAX_EXPORT_BYTES:
        raise ValueError("cell export exceeds the size limit")
    actual = hashlib.sha256(raw).hexdigest()
    if actual != expected:
        raise ValueError("cell export differs from its supplied digest")
    data = json.loads(raw, object_pairs_hook=unique_object)
    if not isinstance(data, dict) or set(data) != {"schema_version", "operation", "status", "detail"} or type(data["schema_version"]) is not int or data["schema_version"] != 1 or data["operation"] != "verified-cell-series" or data["status"] != "ok":
        raise ValueError("unsupported cell export envelope")
    detail = data["detail"]
    keys = {"kind", "version", "verification", "source", "time_source", "cell_units", "cell_mode", "frame_count", "frames"}
    if not isinstance(detail, dict) or set(detail) != keys or detail["kind"] != "verified-fixed-cell-series" or type(detail["version"]) is not int or detail["version"] != 1 or detail["verification"] != "file-integrity-and-component-consistency-only" or detail["time_source"] != "verified-fixed-step-schedule" or detail["cell_units"] != "angstrom" or detail["cell_mode"] != "fixed-orthorhombic":
        raise ValueError("unsupported cell export policy")
    source = detail["source"]
    source_keys = {"run_id", "attempt_id", "record_sha256", "record_digest_matched", "analysis_record_sha256", "analysis_record_digest_matched", "capture_sha256", "trajectory_sha256"}
    if not isinstance(source, dict) or set(source) != source_keys or source["record_digest_matched"] is not True or source["analysis_record_digest_matched"] is not True:
        raise ValueError("source and analysis record pins are required")
    for key in ("record_sha256", "analysis_record_sha256", "capture_sha256", "trajectory_sha256"):
        digest(source[key], key)
    for key in ("run_id", "attempt_id"):
        if not isinstance(source[key], str) or not source[key] or source[key] != source[key].strip():
            raise ValueError(f"invalid {key}")
    frames = detail["frames"]
    if not isinstance(frames, list) or type(detail["frame_count"]) is not int or detail["frame_count"] != len(frames) or len(frames) < 2:
        raise ValueError("invalid cell frame count")
    first_cell, previous_step, first_ratio, selected = None, 0, None, []
    for frame in frames:
        if not isinstance(frame, dict) or set(frame) != {"step", "time_ps", "a_angstrom", "b_angstrom"} or type(frame["step"]) is not int or frame["step"] <= previous_step:
            raise ValueError("invalid cell frame step")
        time = frame["time_ps"]
        if type(time) not in (int, float) or not math.isfinite(time) or time <= 0:
            raise ValueError("invalid cell frame time")
        ratio = time / frame["step"]
        if first_ratio is None:
            first_ratio = ratio
        if abs(time - first_ratio * frame["step"]) > 1e-8 + abs(time) * 1e-10:
            raise ValueError("cell frame time disagrees with fixed-step schedule")
        a, b = frame["a_angstrom"], frame["b_angstrom"]
        if not isinstance(a, list) or not isinstance(b, list) or len(a) != 3 or len(b) != 3 or any(type(v) not in (int, float) or not math.isfinite(v) for v in a + b):
            raise ValueError("invalid cell vectors")
        if a[0] <= 0 or b[1] <= 0 or any(abs(v) > 1e-10 for v in (a[1], a[2], b[0], b[2])):
            raise ValueError("expected positive orthorhombic cell vectors")
        cell = tuple(a + b)
        if first_cell is None:
            first_cell = cell
        if any(abs(v - first_cell[i]) > 1e-5 * max(1.0, abs(first_cell[i])) for i, v in enumerate(cell)):
            raise ValueError("fixed-cell export contains changing cell vectors")
        selected.append({"time_ps": time, "a_angstrom": a, "b_angstrom": b})
        previous_step = frame["step"]
    return source, selected, actual


def assemble(manifest, base):
    if not isinstance(manifest, dict) or set(manifest) != {"schema_version", "temperature_k", "leaflet_lipid_counts", "replicas"} or type(manifest["schema_version"]) is not int or manifest["schema_version"] != 1:
        raise ValueError("unexpected adapter manifest schema")
    replicas = manifest["replicas"]
    if not isinstance(replicas, list) or len(replicas) != 5:
        raise ValueError("exactly five replica exports are required")
    identities = {key: set() for key in ("record_sha256", "analysis_record_sha256", "capture_sha256")}
    adapted, sources = [], []
    for replica in replicas:
        if not isinstance(replica, dict) or set(replica) != {"id", "seed", "equilibration_end_ps", "cell_export", "cell_export_sha256"}:
            raise ValueError("unexpected adapter replica schema")
        if not isinstance(replica["cell_export"], str) or not replica["cell_export"]:
            raise ValueError("missing cell export path")
        path = base / replica["cell_export"]
        source, frames, export_hash = read_export(path, replica["cell_export_sha256"])
        for key, seen in identities.items():
            if source[key] in seen:
                raise ValueError(f"duplicate {key} across replicas")
            seen.add(source[key])
        adapted.append({"id": replica["id"], "seed": replica["seed"],
                        "equilibration_end_ps": replica["equilibration_end_ps"], "frames": frames})
        sources.append({"id": replica["id"], "cell_export_sha256": export_hash, "source": source})
    numeric = screen({"schema_version": 1, "temperature_k": manifest["temperature_k"],
                      "leaflet_lipid_counts": manifest["leaflet_lipid_counts"], "replicas": adapted})
    numeric["cell_exports"] = sources
    numeric["export_authentication"] = "not authenticated; trust independently obtained export bytes and pins"
    numeric["limitations"] += " Fixed-cell diagnostic exports cannot establish a pressure-coupled membrane trajectory."
    return numeric


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    args = parser.parse_args()
    raw = args.manifest.read_bytes()
    result = assemble(json.loads(raw, object_pairs_hook=unique_object), args.manifest.resolve().parent)
    result["manifest_sha256"] = hashlib.sha256(raw).hexdigest()
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
