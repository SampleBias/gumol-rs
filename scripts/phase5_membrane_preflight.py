#!/usr/bin/env python3
"""Match a Phase 5 specification to a conditioned Phase 4 CXCR4 starting model."""

import argparse
import io
import json
from pathlib import Path
import sys
import tarfile

from study_attempt import check_spec, digest, load_json, require


MEMBRANES = (Path(__file__).resolve().parents[1] / "research-results/20261030-sod3-cxcr4"
             / "gates/20261122/phase-04-cxcr4/membranes")


def prepared_model(protein, model_start):
    label = f"{protein}-{model_start}"
    panel_bytes = (MEMBRANES / "panel-readback.json").read_bytes()
    panel = load_json(panel_bytes)
    require(label in panel["models"], "unknown Phase 4 membrane start")
    original = panel["models"][label]["static_comparison"]
    records = MEMBRANES / "conditioned" / label
    names = ("cpu-readback.json", "fine-point.json", "cpu-startup.json")
    receipts = {name: (records / name).read_bytes() for name in names}
    cpu, fine, startup = (load_json(receipts[name]) for name in names)
    endpoint = cpu["stages"][-1]
    require(original["label"] == cpu["label"] == fine["label"] == startup["label"] == label
            and original["passes_static_comparison"] and endpoint["fixed_cell_screens_pass"]
            and endpoint["checkpoint_measurement_only"] and endpoint["platform"] == "CPU"
            and endpoint["restraint_k"] == 0 and fine["passes_static_comparison"]
            and all(fine["projected_force_screens"][engine]["passed"] for engine in ("gumol", "openmm"))
            and startup["geometry"]["completed_steps"] == startup["native"]["completed_steps"] == 4
            and startup["native"]["status"] == "ok" and not startup["native"]["gpu_active"],
            "prepared model lacks a passing fixed-cell or startup record")

    archive = MEMBRANES / (protein.removeprefix("CXCR4_") + ".tar.xz")
    archive_pin = panel["archives"][archive.name]
    archive_bytes = archive.read_bytes()
    require(digest(archive_bytes) == archive_pin, "model archive digest differs from the Phase 4 panel")
    with tarfile.open(fileobj=io.BytesIO(archive_bytes), mode="r:xz") as package:
        build = load_json(package.extractfile(f"{label}/build.json").read())
    pins = build["files_sha256"]
    require(build["label"] == label and pins["system.inpcrd"] == original["coordinate_sha256"] == cpu["coordinates_sha256"]
            and pins["system.prmtop"] == original["topology_sha256"] == cpu["topology_sha256"]
            == fine["topology_sha256"] == startup["topology_sha256"]
            and endpoint["restart_sha256"] == cpu["resumed_from_sha256"]
            == fine["coordinate_sha256"] == startup["coordinate_sha256"], "Phase 4 model identities differ")
    expected = {"topology": pins["system.prmtop"], "coordinates": endpoint["restart_sha256"],
                "selections": pins["tm-amber-indices.txt"]}
    return {"model": label, "inputs_sha256": expected, "panel_sha256": digest(panel_bytes),
            "archive_sha256": archive_pin, "receipts_sha256": {name: digest(data) for name, data in receipts.items()}}


def preflight(spec_path, model_start):
    spec_bytes = spec_path.read_bytes()
    spec = load_json(spec_bytes)
    check_spec(spec)
    model = prepared_model(spec["protein"], model_start)
    for role, pin in model["inputs_sha256"].items():
        require(spec["inputs"][role]["sha256"] == pin, f"{role} hash differs from prepared start {model['model']}")
    return {"schema_version": 1, "status": "ok", "model": model["model"], "spec_sha256": digest(spec_bytes), **model}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", type=Path)
    parser.add_argument("--model-start", choices=(41001, 41002), type=int, required=True,
                        help="Phase 4 coordinate seed, separate from the velocity and thermostat streams")
    args = parser.parse_args()
    try:
        result = preflight(args.spec, args.model_start)
    except (OSError, ValueError, KeyError, IndexError, TypeError, tarfile.TarError) as error:
        print(json.dumps({"status": "error", "error": str(error)}))
        sys.exit(1)
    print(json.dumps(result, allow_nan=False))
