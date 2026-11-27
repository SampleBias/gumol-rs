"""Measure a native setup-state pressure tensor from a verified receptor NPT checkpoint."""
import argparse
import json
import math
import os
from pathlib import Path
import struct
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[5] / "scripts"))
from phase5_membrane_preflight import preflight
from study_attempt import chain, read, require, sha


def number(bits):
    value, = struct.unpack(">d", bytes.fromhex(bits))
    require(math.isfinite(value), "nonfinite checkpoint component")
    return value


def measure(segments, terminal, worker, diagnostic, output):
    proof = chain(segments, terminal, worker)
    first, last = segments[0], segments[-1]
    spec = read(first / "spec.json")
    model = preflight(first / "spec.json", 41001)
    require(proof["run_complete"] and model["model"] == "CXCR4_reference-41001"
            and spec["ensemble"] == "npt" and spec["temperature_k"] in (310.15, 330.),
            "expected a completed reference NPT control at a study temperature")
    prior = read(Path(__file__).with_name("cxcr4-saved-state-pressure.json"))
    require(sha(diagnostic) == prior["cases"]["conditioned"]["state"]["worker_sha256"],
            "pressure diagnostic differs from the conditioned reference measurement")
    state = json.loads(read(last / "checkpoint.json")["payload"])
    phase = json.loads(state["phase"])["phase"]
    cell = [[number(x) for x in row] for row in phase["cell_bits"]]
    require(phase["cell_shape"] == "orthorhombic" and len(cell) == 3 and all(
        len(row) == 3 and all(x == 0 if i != j else x > 20 for j, x in enumerate(row))
        for i, row in enumerate(cell)), "unsupported checkpoint cell")
    atoms = read(last / "native.json")["atoms"]
    require(len(phase["position_bits"]) == len(phase["velocity_bits"]) == atoms == 266965,
            "unexpected reference checkpoint size")
    frame = {"kind": "geometry-frame-not-restart", "step": proof["end"],
             "box_nm": [cell[i][i] / 10 for i in range(3)]}
    for key, field, scale in (("position_bits", "positions_nm", 0.1), ("velocity_bits", "velocities_nm_ps", 100)):
        frame[field] = [[number(x) * scale for x in xyz] for xyz in phase.pop(key)]
    output.mkdir()
    snapshot = output / "geometry.json"
    with snapshot.open("x") as stream:
        json.dump(frame, stream, allow_nan=False, separators=(",", ":"))
    del frame, phase, state
    capture = output / "pressure.json"
    with capture.open("xb") as stdout, (output / "stderr.log").open("xb") as stderr:
        subprocess.run([diagnostic, first / "system.prmtop", first / "system.inpcrd", snapshot,
                        f"--state-step={proof['end']}", f"--expect-atoms={atoms}"],
                       stdout=stdout, stderr=stderr, check=True, timeout=1200,
                       env={**os.environ, "RAYON_NUM_THREADS": "4"})
    measured = read(capture)
    require(measured["atoms"] == atoms and measured["molecules"] == 64426
            and measured["dispersion_correction"] and len(measured["pressure_bar"]) == 3
            and all(math.isfinite(x) for x in measured["pressure_bar"])
            and max(measured["initial_geometry_error"], measured["post_step_geometry_error"]) <= 1e-4,
            "invalid saved-state pressure measurement")
    return {"target_k": spec["temperature_k"], "backend": spec["backend"], "step": proof["end"],
            "terminal_sha256": terminal, "checkpoint_sha256": sha(last / "checkpoint.json"),
            "diagnostic_sha256": sha(diagnostic), "geometry_sha256": sha(snapshot), "capture_sha256": sha(capture),
            "pressure_bar": measured["pressure_bar"], "scope": measured["scope"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("worker", "diagnostic", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--terminal-sha256", required=True)
    parser.add_argument("segments", nargs="+", type=Path)
    args = parser.parse_args()
    print(json.dumps(measure(args.segments, args.terminal_sha256, args.worker.resolve(),
                             args.diagnostic.resolve(), args.output), indent=2, allow_nan=False))
