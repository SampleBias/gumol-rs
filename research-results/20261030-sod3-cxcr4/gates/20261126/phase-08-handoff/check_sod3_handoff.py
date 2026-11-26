"""Replay the four conditioned SOD3 models and check their static structural measurements."""
import argparse
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "phase-07-qualification"))
from condition_disulfides import condition, imaging
from phase6_core import REPAIRS, conditioned_sod3, measure_segments
from phase6_sites import resolve
from study_attempt import canonical, digest, read, require, sha


def check(label, reader, directory):
    repair = REPAIRS / (label + ".json")
    original = read(repair)["native_frame"]
    segment = directory / label
    replayed = condition(label, segment, reader, repair)
    mapping = resolve(label)
    inputs = {role: sha(segment / name) for role, name in
              (("topology", "system.prmtop"), ("coordinates", "system.inpcrd"), ("selections", "selections"))}
    model = conditioned_sod3(mapping, inputs)
    measured = measure_segments(reader, [segment], 1, 1, mapping, secondary=True)
    require(len(measured["frames"]) == measured["secondary"]["frames"] == 1, "expected a single static frame")
    frame = measured["frames"][0]
    primary = {k: v for k, v in measured.items() if k != "secondary"}
    primary["frames"] = [{k: v for k, v in frame.items() if k != "secondary"}]
    require(primary == replayed["native_frame"] == original, "primary readout differs from the archived frame")
    xyz, box = imaging.coordinates(segment / "system.inpcrd", original["atoms"])
    pairs = mapping["sites"]["distances"]
    actual = frame["secondary"]["distances_angstrom"]
    require(len(pairs) == 34 and pairs.keys() == actual.keys(), "unexpected distance identities")
    errors = []
    for name, (a, b) in pairs.items():
        delta = xyz[a - 1] - xyz[b - 1]
        distance = np.linalg.norm(delta - box * np.rint(delta / box))
        errors.append(abs(actual[name] - distance))
    require(max(errors) < 0.0001, "native distance differs from the conditioned Amber coordinates")
    return {"model": model, "mapping_sha256": digest(canonical(mapping)),
            "atoms": measured["atoms"], "selected_atoms": measured["selected_atoms"],
            "distance_count": len(errors), "max_distance_error_angstrom": float(max(errors)),
            "measurements_sha256": digest(canonical(measured))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reader", type=Path, required=True)
    args = parser.parse_args()
    reader = args.reader.resolve(strict=True)
    pin = sha(reader)
    with tempfile.TemporaryDirectory() as work:
        cases = [check(label, reader, Path(work)) for label in imaging.LABELS]
    require(sha(reader) == pin, "reader changed during replay")
    print(json.dumps({"kind": "phase8-sod3-static-handoff-v1", "reader_sha256": pin,
                      "check_sha256": sha(Path(__file__)), "distance_tolerance_angstrom": 0.0001,
                      "cases": cases, "qualified_pilots": 0}, indent=2, allow_nan=False))
