#!/usr/bin/env python3
"""Measure a conditioned study model in a verified fixed-cell Phase 5 engineering backup."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from phase6_sites import CLOSE, GATES, PROTOCOL as SECONDARY_PROTOCOL, archive_model, reader_options, resolve
from phase5_membrane_preflight import preflight
from study_attempt import TIMESTEP_FS, bound_origin, chain, completed_record, digest, load_json, read, require, sha
from study_backup import backup_segments, verify_backup

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / "docs/study-readiness/phase-06-primary-protocol-v1.md"
IMAGING_PROTOCOL = ROOT / "docs/study-readiness/phase-06-sod3-imaging-v1.md"
REPAIRS = GATES / "20261126/phase-07-qualification/disulfides"


def conditioned_sod3(mapping, inputs):
    label = mapping["model"]
    inventory = CLOSE.read_bytes()
    case = load_json(inventory)["sod3_static"]["cases"][label]
    repair_bytes = (REPAIRS / (label + ".json")).read_bytes()
    repair = load_json(repair_bytes)
    expected = {"topology": mapping["topology_sha256"], "coordinates": repair["conditioned_sha256"],
                "selections": mapping["selection_sha256"]}
    require(repair["construct"] == label and repair["initial_sha256"] == case["files_sha256"]["solvent-relaxed.inpcrd"]
            and repair["topology_sha256"] == case["files_sha256"]["system.prmtop"] == expected["topology"]
            and case["selection_sha256"] == expected["selections"] and inputs == expected,
            "inputs differ from the conditioned SOD3 model")
    return {"schema_version": 1, "status": "ok", "model": label, "inputs_sha256": expected,
            "inventory_sha256": digest(inventory), "disulfide_record_sha256": digest(repair_bytes)}


def prepared_model(spec_path, spec, model_start, secondary, origin_pin=None):
    require(spec["ensemble"] == "nvt", "coordinate readback requires fixed-cell NVT")
    label = archive_model(spec["protein"])
    if origin_pin is not None or "origin" in spec:
        require(origin_pin is not None and spec.get("origin", {}).get("sha256") == origin_pin,
                "restored specification differs from independently supplied origin pin")
        origin = bound_origin(spec)
        inputs = {role: spec["inputs"][role]["sha256"] for role in ("topology", "coordinates", "selections")}
        model = {"model": label, "spec_sha256": sha(spec_path), "origin_sha256": origin_pin,
                 "origin_kind": origin["kind"], "origin_cell": origin["cell"], "inputs_sha256": inputs}
        if label == "recovery_water":
            require(origin["kind"] == "phase6-synthetic-origin-v1" and model_start is None
                    and "model_start" not in origin and not secondary
                    and inputs["selections"] == digest(b"1\n2\n3\n"), "unsupported water control")
            return model, None, 3
        if "model_start" in origin:
            require(model_start is None or origin["model_start"] == model_start, "origin model start differs")
            model_start = origin["model_start"]
        mapping = resolve(label, model_start)
        require(inputs["topology"] == mapping["topology_sha256"]
                and inputs["selections"] == mapping["selection_sha256"], "released topology or selection differs from mapping")
        model["model_start"] = model_start
        return model, mapping, 2624 if label.startswith("SOD3_") else 592
    if label.startswith("SOD3_"):
        mapping = resolve(label, model_start)
        inputs = {role: spec["inputs"][role]["sha256"] for role in ("topology", "coordinates", "selections")}
        model = conditioned_sod3(mapping, inputs)
        model["spec_sha256"] = sha(spec_path)
        return model, mapping, 2624
    require(label.startswith("CXCR4_") and model_start in (41001, 41002),
            "CXCR4 requires --model-start 41001 or 41002")
    model = preflight(spec_path, model_start)
    mapping = resolve(label, model_start) if secondary else None
    if mapping:
        require(mapping["topology_sha256"] == model["inputs_sha256"]["topology"] and
                mapping["selection_sha256"] == model["inputs_sha256"]["selections"], "secondary model differs")
    return model, mapping, 592


def measure_segments(reader, segments, cadence, timestep, mapping, secondary):
    args = [reader, str(cadence), str(timestep)]
    with tempfile.TemporaryDirectory() as work:
        if mapping:
            args.extend(reader_options(Path(work), mapping, secondary))
        output = subprocess.run([*args, *segments], capture_output=True)
    require(output.returncode == 0, output.stderr.decode(errors="replace").strip() or "coordinate reader failed")
    measurements = load_json(output.stdout)
    if mapping and mapping["anchors"]:
        require(all(measurements["assembly"][k] == v for k, v in mapping["anchors"].items()),
                "reader returned different SOD3 assembly anchors")
    return measurements


def analyze(backup, terminal_pin, model_start, worker, reader, secondary=False, origin_pin=None):
    receipt = verify_backup(backup, terminal_pin)
    require(receipt["run_complete"], "a complete Phase 5 chain is required")
    segments = backup_segments(backup, terminal_pin)
    first = segments[0]
    spec_path = first / "spec.json"
    spec = read(spec_path)
    model, mapping, expected_atoms = prepared_model(spec_path, spec, model_start, secondary, origin_pin)
    worker, reader = worker.resolve(strict=True), reader.resolve(strict=True)
    reader_pin = sha(reader)
    native_receipt = chain(segments, terminal_pin, worker)
    measurements = measure_segments(reader, segments, spec["frame_every"], TIMESTEP_FS[spec["profile"]], mapping, secondary)
    require(measurements["selected_atoms"] == expected_atoms and
            len(measurements["frames"]) == spec["total_steps"] // spec["frame_every"], "unexpected selection or frame count")
    files = []
    pin = terminal_pin
    for segment in reversed(segments):
        record = completed_record(segment, pin)
        entry = {"attempt.json": pin, "segment.trr": record["files"]["segment.trr"]["sha256"]}
        if origin_pin is not None:
            entry.update(start=record["start"], end=record["end"], parent=record["parent"],
                         checkpoint_sha256=record["files"]["checkpoint.json"]["sha256"])
        files.append(entry)
        pin = record["parent"]["record_sha256"] if record["parent"] else None
    files.reverse()
    require(sha(reader) == reader_pin and verify_backup(backup, terminal_pin) == receipt,
            "reader or backup changed during analysis")
    result = {"schema_version": 1, "kind": "phase6-engineering-backbone-rmsd", "screen_eligible": False,
            "model": model, "source_cell": read(first / "cell.json")["source_cell"],
            "chain": native_receipt, "terminal_record_sha256": terminal_pin, "segments": files,
            "reference_step": measurements["frames"][0]["step"], "measurements": measurements,
            "implementation_sha256": {"coordinate_reader": reader_pin, "phase5_worker": sha(worker),
                                      "protocol": sha(PROTOCOL), **{p: sha(ROOT / "scripts" / p) for p in
                                      ("phase6_core.py","study_attempt.py","study_backup.py","phase5_membrane_preflight.py","phase2.py")}}}

    if mapping and mapping["anchors"]:
        result["implementation_sha256"].update(imaging_protocol=sha(IMAGING_PROTOCOL),
                                               site_mapper=sha(ROOT / "scripts/phase6_sites.py"))
    if secondary:
        result.update(schema_version=2, kind="phase6-engineering-structural-observables", secondary_mapping=mapping)
        result["implementation_sha256"].update(secondary_protocol=sha(SECONDARY_PROTOCOL),
                                               site_mapper=sha(ROOT / "scripts/phase6_sites.py"))
    if origin_pin is not None:
        result.update(schema_version=3, kind="phase6-origin-bound-engineering-readout")
        if mapping:
            result["implementation_sha256"]["site_mapper"] = sha(ROOT / "scripts/phase6_sites.py")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backup", type=Path)
    parser.add_argument("--record-sha256", required=True)
    parser.add_argument("--origin-sha256", help="independently retained release or rehearsal digest for a v3 specification")
    parser.add_argument("--model-start", type=int, choices=(41001,41002), help="required for CXCR4 only")
    parser.add_argument("--worker", type=Path, required=True, help="trusted Phase 5 worker matching the recorded build")
    parser.add_argument("--reader", type=Path, required=True, help="locally built study_core_rmsd executable")
    parser.add_argument("--secondary", action="store_true", help="include the v1 secondary measurements")
    args = parser.parse_args()
    try:
        result = analyze(args.backup, args.record_sha256, args.model_start, args.worker, args.reader,
                         args.secondary, args.origin_sha256)
        print(json.dumps(result, allow_nan=False))
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as exc:
        print(json.dumps({"status":"error","error":str(exc)}))
        sys.exit(1)
