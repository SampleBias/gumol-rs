"""Run paired 32-step NPT restart controls on the conditioned reference model."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import time

from phase5_recovery_probe import probe
from study_attempt import canonical, read, require, sha


def pressure_check(samples, temperature, expected_steps=32):
    require([row["step"] for row in samples] == list(range(1, expected_steps + 1)),
            "incomplete pressure history")
    trials = []
    axes = set()
    for row in samples:
        trial = row["trial"]
        if trial is None:
            continue
        old, proposed = trial["old_volume_A3"], trial["proposed_volume_A3"]
        x, y, z = trial["scale"]
        require(x == y and ((x == 1) != (z == 1)), "unexpected proposal axis")
        axes.add("normal" if x == 1 else "lateral")
        require(math.isclose(proposed / old, x * y * z, rel_tol=1e-10), "trial volume differs")
        # Convert internal energies to kJ/mol and angstrom^3 to nm^3 before applying pV.
        delta = trial["energy_change_internal"] * 10000
        cost = ((delta + 0.0602214076 * (proposed - old) / 1000) / (0.00831446261815324 * temperature)
                - 64426 * math.log(proposed / old))
        uniform = trial["uniform"]
        accepted = uniform == 0 or cost <= 0 or math.log(uniform) < -cost
        actual = proposed if accepted else old
        require(abs(cost - trial["cost"]) <= 0.001 and accepted == trial["accepted"]
                and math.isclose(actual, row["volume_A3"], rel_tol=1e-10), "pressure work or decision differs")
        trials.append({"step": row["step"], "accepted": accepted, "cost_error": abs(cost - trial["cost"])})
    require([t["step"] for t in trials] == list(range(4, expected_steps + 1, 4)), "missing pressure proposals")
    return {"axes": sorted(axes), "trials": trials, "both_axes_and_decisions_observed":
            len(axes) == 2 and {t["accepted"] for t in trials} == {False, True}}


def run_arm(worker, model, arm, temperature, output):
    root = output / arm
    root.mkdir()
    script = Path(__file__).resolve().with_name("study_attempt.py")
    command = [sys.executable, "-B", script, "specification", worker, model/"study.toml", model/"system.prmtop",
               model/"system.inpcrd", model/"tm-amber-indices.txt", "--matrix", model/"matrix.csv",
               "--stage", "pilot", "--protein", "CXCR4_reference", "--replicate-seed", "1", "--condition", arm,
               "--temperature-k", str(temperature), "--ensemble", "npt", "--timestep-fs", "1",
               "--backend", "strict-gpu", "--target-host", "rtx-pro-6000", "--frame-every", "4",
               "--total-steps", "32", "--wall-seconds", "1200", "--address-space-mib", "134217728",
               "--file-limit-mib", "2048"]
    spec = root / "spec.json"
    spec.write_bytes(subprocess.check_output(command))
    before = time.monotonic()
    receipt = probe(worker, spec, sha(spec), [16], root/"live", root/"backup")
    rows = [json.loads(line) for line in (root/"live/uninterrupted/samples.jsonl").read_text().splitlines()]
    diagnostics = pressure_check(rows, temperature)
    result = {"target_k": temperature, "scope": "engineering NPT startup and restart", "steps": 32,
              "duration_ps": 0.032, "frame_cadence_ps": 0.004, "source_sha256": sha(Path(__file__)),
              "spec_sha256": sha(spec), "worker_sha256": sha(worker), "terminal_sha256": receipt["segment_pins"][-1],
              "pressure": diagnostics, "restart": receipt, "elapsed_seconds": time.monotonic() - before,
              "passed_restart": receipt["passed"], "qualified_for_study": False}
    (root/"result.json").write_bytes(canonical(result))
    print(arm, "terminal", result["terminal_sha256"], "restart", receipt["passed"], flush=True)
    return receipt["passed"] and diagnostics["both_axes_and_decisions_observed"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("worker", "model", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    model = args.model.resolve()
    release = read(model/"release.json")
    require(release["construct"] == "CXCR4_reference-41001" and release["preheating_trial_checks_passed"]
            and release["fine"]["molecules"] == 64426 and all(
                release[level][field] == sha(model/name) for level in ("coarse", "fine")
                for name, field in (("system.prmtop", "topology_sha256"), ("system.inpcrd", "coordinates_sha256"))),
            "reference preparation differs")
    args.output.mkdir()
    passed = []
    for arm, temp in (("physiologic", 310.15), ("thermal", 330.0)):
        try:
            passed.append(run_arm(args.worker.resolve(), model, arm, temp, args.output.resolve()))
        except (ValueError, OSError, subprocess.SubprocessError) as error:
            (args.output/arm/"error.txt").write_text(str(error))
            print(arm, str(error), file=sys.stderr, flush=True)
            passed.append(False)
    sys.exit(0 if all(passed) else 1)
