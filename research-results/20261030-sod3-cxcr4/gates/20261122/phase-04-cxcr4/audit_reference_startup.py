"""Verify a native fixed-cell CPU startup against its archived CXCR4 model."""

import argparse
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4] / "scripts"))
from phase2 import load_json, sha, verify_history

RECORDS = HERE / "membranes" / "conditioned" / "CXCR4_reference-41001"
CONFIG = HERE / "membranes" / "reference-cpu-startup.toml"


def audit(run, stdout, binary, records=RECORDS):
    cpu = load_json((records / "cpu-readback.json").read_text())
    point = load_json((records / "fine-point.json").read_text())
    panel = load_json((CONFIG.parent / "panel-readback.json").read_text())
    parent = panel["models"][cpu["label"]]["static_comparison"]
    receipt = cpu["stages"][-1]
    top = sha(run / "system.prmtop")
    coordinates = sha(run / "conditioned.inpcrd")
    if not (receipt["fixed_cell_screens_pass"] and receipt["checkpoint_measurement_only"]
            and receipt["platform"] == "CPU" and receipt["restraint_k"] == 0
            and point["passes_static_comparison"] and point["label"] == cpu["label"]
            and all(point["projected_force_screens"][engine]["passed"] for engine in ("gumol", "openmm"))
            and point["coordinate_sha256"] == coordinates == receipt["restart_sha256"]
            and point["topology_sha256"] == top == cpu["topology_sha256"] == parent["topology_sha256"]
            and cpu["coordinates_sha256"] == parent["coordinate_sha256"]
            and sha(CONFIG) == sha(run / "input.toml")):
        raise ValueError("startup inputs differ from the fixed-cell and fine-grid receipts")
    native = load_json(stdout.read_text())
    if not (native["operation"] == "run" and native["status"] == "ok"
            and native["atoms"] == point["atoms"] and native["steps"] == native["completed_steps"] == 4
            and native["physical_time_fs"] == 4 and not native["gpu_requested"] and not native["gpu_active"]
            and not native["gpu_coulomb_active"]
            and not native["gpu_force_calls"] and not native["gpu_coulomb_calls"]
            and not native["gpu_fallback_calls"] and not native["gpu_coulomb_fallback_calls"]
            and not native["gpu_errors"] and not native["gpu_coulomb_errors"]):
        raise ValueError("incomplete native CPU startup")
    history = run / "constraints.jsonl"
    geometry = verify_history(history, 4)
    with history.open() as stream:
        header = load_json(next(stream))
        steps = [record for line in stream if (record := load_json(line))["kind"] == "step"]
    if (geometry["constraint_count"] != cpu["water_constraints"]["total_constraints"]
            or header["initial_step"] != 0 or header["atoms"] != native["atoms"]):
        raise ValueError("constraint history differs from the prepared reference")
    samples = [line.split() for line in (run / "startup.dat").read_text().splitlines()
               if line.strip() and not line.startswith("#")]
    if len(samples) != len(steps):
        raise ValueError("temperature or volume sample missing")
    for row, sample in zip(steps, samples):
        index, temperature, volume = sample
        temperature, volume = float(temperature), float(volume)
        if int(index) != row["step"] or not 0 < temperature < 1000 or not math.isfinite(volume) or volume <= 0:
            raise ValueError("invalid startup sample")
        row.update(temperature_K=temperature, volume_A3=volume)
    with (run / "conditioned.inpcrd").open() as restart:
        for line in restart:
            if line.strip():
                cell_line = line
    a, b, c, alpha, beta, gamma = map(float, cell_line.split())
    if (alpha, beta, gamma) != (90., 90., 90.) or not math.isclose(
            steps[0]["volume_A3"], a*b*c, rel_tol=1e-12):
        raise ValueError("startup volume differs from the prepared orthorhombic cell")
    if any(row["volume_A3"] != steps[0]["volume_A3"] for row in steps):
        raise ValueError("cell volume changed in fixed-cell startup")
    return {"label": cpu["label"], "topology_sha256": top, "coordinate_sha256": coordinates,
            "config_sha256": sha(CONFIG), "binary_sha256": sha(binary), "stdout_sha256": sha(stdout),
            "samples_sha256": sha(run / "startup.dat"), "native": native, "geometry": geometry,
            "initial_maximum_relative_error": header["initial_maximum_relative_error"], "samples": steps}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("gumol_stdout", type=Path)
    parser.add_argument("gumol_binary", type=Path)
    parser.add_argument("--records", type=Path, default=RECORDS,
                        help="directory with the model's CPU readback and fine-grid comparison")
    args = parser.parse_args()
    print(json.dumps(audit(args.run_directory, args.gumol_stdout, args.gumol_binary, args.records),
                     indent=2, allow_nan=False))
