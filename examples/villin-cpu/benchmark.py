#!/usr/bin/env python3
"""Prepare, check and time the public villin example on one Linux CPU."""
import argparse
import contextlib
import json
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import sys
import time

if __name__ == "__main__":
    for variable in ("RAYON_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "OPENMM_CPU_THREADS"):
        os.environ[variable] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STUDY = ROOT / "research-results/20261030-sod3-cxcr4"
sys.path.insert(0, str(STUDY))
import validate_villin_xml_amber as fixture


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def static_check(work, probe):
    receipt = json.loads(fixture.REPORT.read_text())
    pins = {Path(k).name: v for k, v in receipt["inputs_sha256"].items()}
    sources = [fixture.PDB, fixture.DATA / "amber14-all.xml", fixture.DATA / "amber14/protein.ff14SB.xml",
               fixture.DATA / "amber14/tip3p.xml"]
    if any(fixture.sha(p) != pins[p.name] for p in sources):
        raise ValueError("installed villin or Amber XML differs from the published input")
    fixture.OUT = work
    with (work / "preparation.json").open("w") as stream, contextlib.redirect_stdout(stream):
        fixture.prepare()
    coords = work / "frame0.inpcrd"
    expected = next(v for k, v in receipt["output_sha256"].items() if Path(k).name == coords.name)
    if fixture.sha(coords) != expected:
        raise ValueError("serialized starting coordinates differ from the published input")
    shutil.copyfile(fixture.PDB, work / "villin.pdb")
    fixture.reference(0, "1e-10", False)
    with (work / "gumol-0.stdout").open("w") as out, (work / "static.stderr").open("w") as err:
        subprocess.run([probe, work / "villin.prmtop", coords, "1e-9"], stdout=out, stderr=err, check=True)
    energy, forces = fixture.gumol_output(0)
    with np.load(work / "reference-0-1e-10.npz") as ref:
        reference_energy = float(ref["energy"])
        comparison = fixture.force_check(forces, ref["forces"], .01, 1e-4)
    error = abs(energy - reference_energy)
    limit = .01 + 1e-5 * abs(reference_energy)
    if not np.isfinite(error) or error > limit or comparison["components_over_limit"]:
        raise ValueError(f"starting-frame agreement failed: energy error {error}, forces {comparison}")
    return dict(energy_kj_mol=energy, reference_energy_kj_mol=reference_energy,
                energy_error_kj_mol=error, energy_limit_kj_mol=limit,
                force_components=forces.size, forces_kj_mol_nm=comparison,
                source_sha256={p.name: fixture.sha(p) for p in sources})


def timed_run(work, number, binary):
    directory = work / f"run-{number}"
    directory.mkdir()
    for name in ("run.toml", "backbone.toml"):
        shutil.copyfile(HERE / name, directory / name)
    with (directory / "cli.json").open("w") as stdout, (directory / "gumol.log").open("w") as stderr:
        start = time.perf_counter()
        subprocess.run([binary, "--output-format", "json", "run.toml"], cwd=directory,
                       stdout=stdout, stderr=stderr, check=True)
        seconds = time.perf_counter() - start
    cli = json.loads((directory / "cli.json").read_text())
    if (cli["status"] != "ok" or cli["atoms"] != 8867 or cli["completed_steps"] != 200
            or cli["physical_time_fs"] != 200 or cli["gpu_requested"] or cli["gpu_active"]):
        raise ValueError(f"unexpected run result: {cli}")
    result = dict(run=number, wall_seconds=seconds, seconds_per_step=seconds / cli["completed_steps"],
                  ns_per_day=cli["physical_time_fs"] * 1e-6 * 86400 / seconds,
                  steps=cli["completed_steps"], physical_time_fs=cli["physical_time_fs"],
                  engine_version=cli["version"], trajectory_sha256=fixture.sha(directory / "villin.trr"))
    save(directory / "timing.json", result)
    print(f"repeat {number}: {seconds:.3f} wall seconds", flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for inputs, timings and trajectories")
    parser.add_argument("--bin-dir", type=Path, default=ROOT / "target/release")
    parser.add_argument("--cpu", type=int, default=min(os.sched_getaffinity(0)), help="one allowed logical CPU")
    args = parser.parse_args()
    os.sched_setaffinity(0, {args.cpu})
    binary = (args.bin_dir / "gumol").resolve(strict=True)
    probe = (args.bin_dir / "examples/phase2_pme_configured_virial").resolve(strict=True)
    work = args.output.resolve()
    work.mkdir(parents=True, exist_ok=False)
    comparison = static_check(work, probe)
    save(work / "starting-frame.json", comparison)
    print("starting-frame energy and force checks passed", flush=True)
    runs = [timed_run(work, number, binary) for number in range(1, 4)]
    model = next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                 if line.startswith("model name"))
    rates = [run["ns_per_day"] for run in runs]
    tracked_inputs = [binary, probe, HERE / "run.toml", HERE / "backbone.toml",
                      work / "villin.prmtop", work / "frame0.inpcrd", work / "villin.pdb"]
    save(work / "benchmark.json", dict(
        workload="200 steps of fixed-volume villin NVT per fresh process, including initialization and output",
        engine_checkout=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        cpu_model=model, logical_cpu=args.cpu, threads=1, platform=platform.platform(), cloud_compute_usd=0,
        sha256={p.name: fixture.sha(p) for p in tracked_inputs}, starting_frame=comparison, runs=runs,
        median_seconds_per_step=statistics.median(run["seconds_per_step"] for run in runs),
        median_ns_per_day=statistics.median(rates), range_ns_per_day=[min(rates), max(rates)]))


if __name__ == "__main__":
    main()
