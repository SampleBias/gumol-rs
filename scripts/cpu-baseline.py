#!/usr/bin/env python3
"""Compare prebuilt CPU probes serially, with fixed threads and no Cargo timing.

All workloads are synthetic. CLI output files live in a temporary directory.
Uses a small C/Linux wait4 helper for peak RSS without inheriting Python's RSS.
Requires cc; the helper is built once outside measured intervals.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import statistics
import subprocess
import tempfile
import time


def measure(command, threads, helper, cwd=None):
    with tempfile.TemporaryDirectory(prefix="gumol-time-") as temp:
        memory = Path(temp) / "rss"
        start = time.perf_counter()
        result = subprocess.run(
            [str(helper), str(memory), *command],
            env={**os.environ, "RAYON_NUM_THREADS": str(threads)},
            cwd=cwd, text=True, capture_output=True, check=True,
        )
        wall_ms = (time.perf_counter() - start) * 1000
        data = json.loads(result.stdout)
        data.update(wall_ms=wall_ms, peak_rss_kib=int(memory.read_text()))
        return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before-cpu", required=True, type=Path)
    parser.add_argument("--after-cpu", required=True, type=Path)
    parser.add_argument("--before-dynamics", type=Path)
    parser.add_argument("--after-dynamics", type=Path)
    parser.add_argument("--cli", type=Path, help="also measure actual Energy + XYZ output cost")
    parser.add_argument("--cpu-workloads", nargs="+", choices=["mc", "mc-dense", "neighbor", "thin", "pme", "pme-forces"],
                        help="optional subset of CPU workloads")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.repeats < 3 or args.threads < 1:
        parser.error("require at least three repeats and one thread")
    if bool(args.before_dynamics) != bool(args.after_dynamics):
        parser.error("both dynamics binaries are required together")
    with tempfile.TemporaryDirectory(prefix="gumol-measure-") as temp:
        helper = Path(temp) / "measure-process"
        subprocess.run(["cc", "-O2", "-Wall", "-Wextra", "-o", str(helper),
                        str(Path(__file__).with_name("measure-process.c"))], check=True)
        benchmark(args, helper)


def benchmark(args, helper):
    binaries = {
        name: str(path.resolve()) for name, path in vars(args).items()
        if name in {"before_cpu", "after_cpu", "before_dynamics", "after_dynamics", "cli"}
        and path is not None
    }
    record = {
        "synthetic": True, "threads": args.threads, "repeats": args.repeats,
        "platform": platform.platform(),
        "cpu": next(line.split(":", 1)[1].strip() for line in
                    Path("/proc/cpuinfo").read_text().splitlines() if line.startswith("model name")),
        "binaries": {name: {"path": path, "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest()}
                     for name, path in binaries.items()},
        "results": [], "summary": [],
    }
    cases = [("cpu", [work, str(n), str(steps)]) for work, n, steps in [
        ("mc", 500, 1000), ("mc", 2000, 1000), ("mc", 8000, 1000),
        ("mc-dense", 2000, 1000), ("mc-dense", 8000, 1000),
        ("neighbor", 8000, 10), ("thin", 8000, 10),
        ("pme", 500, 10), ("pme", 2000, 10),
        ("pme-forces", 500, 10), ("pme-forces", 2000, 10),
    ]]
    if args.cpu_workloads:
        cases = [(suite, options) for suite, options in cases if options[0] in args.cpu_workloads]
    if args.before_dynamics:
        cases += [("dynamics", ["--workload", work, "--atoms", "2000", "--steps", "100",
                                "--output-frequency", str(freq)])
                  for work in ["lj", "charged", "cascade"] for freq in [0, 10]]

    def save():
        args.output.write_text(json.dumps(record, indent=2) + "\n")

    def summarize(label, samples):
        summary = {"case": label}
        for metric in ["elapsed_ms", "setup_ms", "wall_ms", "peak_rss_kib", "physical_fs",
                       "observable_ms", "physical_time_fs", "output_bytes"]:
            values = [s[metric] for s in samples if metric in s and s[metric] is not None]
            if values:
                summary[metric] = {"median": statistics.median(values), "min": min(values), "max": max(values)}
        record["summary"].append(summary)
        print(json.dumps(summary), flush=True)

    for suite, options in cases:
        label = suite + " " + " ".join(options)
        samples = {"before": [], "after": []}
        for repeat in range(args.repeats):
            # Alternate execution order to reduce systematic warmup/drift bias.
            for variant in (["before", "after"] if repeat % 2 == 0 else ["after", "before"]):
                data = measure([binaries[f"{variant}_{suite}"], *options], args.threads, helper)
                samples[variant].append(data)
                record["results"].append(dict(case=label, variant=variant, repeat=repeat, **data))
            for field in ["checksum", "initial_energy", "final_energy", "physical_fs", "frenkel_pairs"]:
                if field in samples["before"][-1]:
                    old, new = (samples[v][-1][field] for v in ["before", "after"])
                    if not math.isclose(old, new, rel_tol=1e-9, abs_tol=1e-9):
                        raise ValueError(f"{label}: {field} mismatch: {old} vs {new}")
            save()
        for variant in ["before", "after"]:
            summarize(label + " " + variant, samples[variant])
        save()

    if args.cli:
        with tempfile.TemporaryDirectory(prefix="gumol-output-") as temp:
            root = Path(temp)
            structure = root / "atoms.xyz"
            structure.write_text("1000\nsynthetic simple cubic argon\n" + "".join(
                f"Ar {x * 4 + .01 * ((x + y) % 3)} {y * 4} {z * 4}\n"
                for x in range(10) for y in range(10) for z in range(10)))
            for frequency in [0, 1, 10, 100]:
                outputs = "" if frequency == 0 else (
                    f'outputs = [{{type="Energy",file="energy.dat",frequency={frequency}}},'
                    f'{{type="Trajectory",file="trajectory.xyz",frequency={frequency}}}]')
                input_file = root / "input.toml"
                input_file.write_text(f'''[input]
version = 1
[[systems]]
file = "atoms.xyz"
cell = 40
[systems.potentials.pairs]
Ar-Ar = {{type="lj",sigma="3 A",epsilon="1 kJ/mol",cutoff={{force_shifted="5 A"}}}}
[[simulations]]
nsteps = 100
{outputs}
[simulations.propagator]
type = "MolecularDynamics"
timestep = "0.01 fs"
integrator = {{type="VelocityVerlet"}}
''')
                samples = []
                for repeat in range(args.repeats):
                    data = measure([binaries["cli"], "--quiet", "--output-format", "json",
                                    str(input_file)], args.threads, helper, cwd=root)
                    if data["completed_steps"] != 100 or not math.isclose(data["physical_time_fs"], 1.0):
                        raise ValueError("CLI physical time/step mismatch")
                    data["output_bytes"] = sum((root / name).stat().st_size for name in
                                               ["energy.dat", "trajectory.xyz"]) if frequency else 0
                    samples.append(data)
                    record["results"].append(dict(case=f"cli outputs {frequency}", repeat=repeat, **data))
                summarize(f"cli outputs {frequency}", samples)
                save()


if __name__ == "__main__":
    main()
