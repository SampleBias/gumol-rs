"""Read reciprocal-only, nonreciprocal and total forces on the pinned static CXCR4 frame."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import openmm as mm
from openmm import unit

from finer_cuda_check import FRAME_ARRAYS, GRID, WORKLOAD_SHA
import openmm_cuda_benchmark as benchmark


def forces(context, mask=-1):
    state = context.getState(getForces=True, groups=mask)
    array = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    benchmark.require(array.shape == (266965, 3) and np.isfinite(array).all(), "invalid force readback")
    return array


def measure(model, frame, output, engine):
    require = benchmark.require
    require(benchmark.sha(Path(benchmark.__file__)) == WORKLOAD_SHA, "Amber preparation changed")
    require(mm.version.version == "8.6.1.dev-b399af4", "OpenMM version differs")
    with np.load(frame, allow_pickle=False) as data:
        positions, box = data["positions"], data["box"]
    for key, array in (("positions", positions), ("box", box)):
        require(hashlib.sha256(array.tobytes()).hexdigest() == FRAME_ARRAYS[key], f"saved {key} differs")
    platform = mm.Platform.getPlatformByName(engine)
    props = {}
    device = None
    if engine == "CUDA":
        device = subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version,memory.total",
                                         "--format=csv,noheader,nounits"], text=True).strip()
        require("RTX PRO 6000" in device and "\n" not in device, "expected the single RTX PRO 6000 hardware class")
        props = {"Precision": "double", "DeviceIndex": "0", "UseCpuPme": "false", "DeterministicForces": "true"}

    system, _, nb = benchmark.prepare(model)
    require(all(f.getForceGroup() == 0 for f in system.getForces()) and nb.getReciprocalSpaceForceGroup() == -1
            and nb.getIncludeDirectSpace() and nb.getNonbondedMethod() == mm.NonbondedForce.PME, "unexpected initial groups")
    nb.setPMEParameters(4.5 / unit.nanometer, *GRID)
    system.setDefaultPeriodicBoxVectors(*(np.diag(box) * unit.nanometer))
    output.mkdir()
    digests = {}
    repeat_errors = {}
    for split in (False, True):
        if split:
            nb.setReciprocalSpaceForceGroup(1)
        integrator = mm.VerletIntegrator(1 * unit.femtosecond)
        ctx = mm.Context(system, integrator, platform, props)
        active = {k: platform.getPropertyValue(ctx, k) for k in props}
        require(ctx.getPlatform().getName() == engine and active == props, "unexpected platform or precision")
        ctx.setPositions(positions * unit.nanometer)
        alpha, *grid = nb.getPMEParametersInContext(ctx)
        require(tuple(grid) == GRID and abs(alpha - 4.5) < 1e-7, "unexpected effective PME")
        queries = (("original_total", -1),)
        if split:
            # Group 0 contains every original force except the reciprocal PME term now assigned to group 1.
            queries = (("reciprocal", 1 << 1), ("nonreciprocal", 1 << 0), ("grouped_total", -1))
        for key, mask in queries:
            path = output / (key + ".npy")
            with path.open("xb") as stream:
                np.save(stream, forces(ctx, mask), allow_pickle=False)
            digests[key] = benchmark.sha(path)
        if split:
            empty_max = float(np.abs(forces(ctx, 1 << 2)).max())
            for key, mask in reversed(queries[:2]):
                previous = np.load(output / (key + ".npy"), allow_pickle=False)
                repeat_errors[key] = float(np.max(np.abs(forces(ctx, mask) - previous)))
        del ctx, integrator
    return {"platform": engine, "precision": "double", "device": device, "properties": active,
            "openmm": mm.version.version, "numpy": np.__version__, "force_unit": "kJ/mol/nm",
            "atoms": system.getNumParticles(), "constraints": system.getNumConstraints(), "mesh": grid,
            "alpha_per_nm": alpha, "amber_sha256": benchmark.PINS, "frame_arrays_sha256": FRAME_ARRAYS,
            "worker_sha256": benchmark.sha(Path(__file__)), "benchmark_sha256": WORKLOAD_SHA,
            "force_sha256": digests, "empty_group_max_abs": empty_max, "reverse_order_max_abs_difference": repeat_errors}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("frame", type=Path)
    parser.add_argument("output", type=Path, help="new local directory")
    parser.add_argument("--platform", required=True, choices=("Reference", "CUDA"))
    args = parser.parse_args()
    result = measure(args.model, args.frame, args.output, args.platform)
    (args.output / "split.json").write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
    print("SPLIT_COMPLETE " + json.dumps(result, allow_nan=False), flush=True)
