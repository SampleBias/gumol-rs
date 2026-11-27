"""Measure one fresh-context force-request sequence on the archived CXCR4 frame per process."""
import argparse
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess

import numpy as np
import openmm as mm
from openmm import unit

from finer_cuda_check import FRAME_ARRAYS, GRID, WORKLOAD_SHA
import openmm_cuda_benchmark as benchmark


MASKS = {"reciprocal": 2, "nonreciprocal": 1, "all": -1, "empty": 4}
# Each list gives the requests between the initial and final reciprocal read.
INTERVENING = {
    "repeat": ("reciprocal",),
    "nonreciprocal": ("nonreciprocal",),
    "combined": ("all",),
    "empty": ("empty",),
    "prefix_total": ("nonreciprocal", "all"),
    "prefix_empty": ("nonreciprocal", "all", "empty"),
    "prior_order": ("nonreciprocal", "all", "empty", "nonreciprocal"),
}


def retain(array, output):
    buffer = io.BytesIO()
    np.save(buffer, array, allow_pickle=False)
    data = buffer.getbuffer()
    digest = sha256(data).hexdigest()
    path = output / (digest + ".npy")
    if path.exists():
        benchmark.require(benchmark.sha(path) == digest, "existing array checksum differs")
    else:
        with path.open("xb") as stream:
            stream.write(data)
    return digest


def measure(model, frame, output, engine, case):
    require = benchmark.require
    require(benchmark.sha(Path(benchmark.__file__)) == WORKLOAD_SHA and mm.version.version == "8.6.1.dev-b399af4",
            "different engine or Amber preparation")
    with np.load(frame, allow_pickle=False) as data:
        positions, box = data["positions"], data["box"]
    for k, a in (("positions", positions), ("box", box)):
        require(sha256(a.tobytes()).hexdigest() == FRAME_ARRAYS[k], f"different saved {k}")
    platform = mm.Platform.getPlatformByName(engine)
    properties = {}
    device = None
    if engine == "CUDA":
        device = subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version,memory.total",
                                         "--format=csv,noheader,nounits"], text=True).strip()
        require("RTX PRO 6000" in device and "\n" not in device, "expected one RTX PRO 6000")
        properties = {"Precision": "double", "DeviceIndex": "0", "UseCpuPme": "false", "DeterministicForces": "true"}

    system, _, nb = benchmark.prepare(model)
    require(all(f.getForceGroup() == 0 for f in system.getForces()) and nb.getReciprocalSpaceForceGroup() == -1
            and nb.getNonbondedMethod() == mm.NonbondedForce.PME and nb.getIncludeDirectSpace(), "unexpected grouping")
    nb.setPMEParameters(4.5 / unit.nanometer, *GRID)
    system.setDefaultPeriodicBoxVectors(*(np.diag(box) * unit.nanometer))
    output.mkdir(parents=True, exist_ok=True)
    receipt = output / (case + ".json")
    require(not receipt.exists(), f"case already recorded: {case}")
    reads = []
    # Match the historical worker's ungrouped context before creating each new split context.
    sequence = ("reciprocal", *INTERVENING[case], "reciprocal")
    for label, requests in (("original", ("all",)), ("split", sequence)):
        if label == "split":
            nb.setReciprocalSpaceForceGroup(1)
        integrator = mm.VerletIntegrator(1 * unit.femtosecond)
        context = mm.Context(system, integrator, platform, properties)
        require(context.getPlatform().getName() == engine and
                {k: platform.getPropertyValue(context, k) for k in properties} == properties, "platform differs")
        context.setPositions(positions * unit.nanometer)
        alpha, *mesh = nb.getPMEParametersInContext(context)
        require(mesh == list(GRID) and abs(alpha-4.5) < 1e-7, "PME grid differs")
        for request in requests:
            state = context.getState(getForces=True, groups=MASKS[request])
            array = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
            require(array.shape == (266965, 3), "invalid array shape")
            reads.append({"context": label, "request": request, "sha256": retain(array, output)})
        del context, integrator
    record = {"case": case, "reads": reads, "engine": engine, "openmm": mm.version.version, "numpy": np.__version__,
              "force_unit": "kJ/mol/nm", "mesh": mesh, "alpha_per_nm": alpha, "properties": properties, "gpu": device,
              "worker_sha256": benchmark.sha(Path(__file__)), "benchmark_sha256": WORKLOAD_SHA,
              "amber_sha256": benchmark.PINS, "frame_arrays_sha256": FRAME_ARRAYS}
    with receipt.open("x") as stream:
        stream.write(json.dumps(record, indent=2, allow_nan=False) + "\n")
    print("ORDER_CASE " + case + " " + benchmark.sha(receipt), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("model", "frame", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--platform", required=True, choices=("CUDA", "Reference"))
    p.add_argument("--case", required=True, choices=INTERVENING)
    a = p.parse_args()
    measure(a.model, a.frame, a.output, a.platform, a.case)
