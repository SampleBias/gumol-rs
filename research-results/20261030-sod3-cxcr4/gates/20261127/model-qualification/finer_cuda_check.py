"""Check the saved CXCR4 frame and time the finer mesh with the archived benchmark."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import openmm as mm
from openmm import unit

import openmm_cuda_benchmark as benchmark


GRID = (512, 540, 672)
WORKLOAD_SHA = "c44ae1d179a6099947f81c2ad68c8f37efa1a0595b69afe0b043be1393d0b1ac"
FRAME_ARRAYS = {
    "positions": "1c4877d795ac65b2d31aa4bac362c5a2d4153a490ab920bab5275015f0fe74e8",
    "box": "c5cf58fc8d1f034c62d00110d2d9515c521974e88c0fbe410091c82b0ebfd4a4",
}


def emit(kind, data):
    print(kind + " " + json.dumps(data, allow_nan=False), flush=True)


def static_force(model, frame, output, platform_name, precision):
    platform = mm.Platform.getPlatformByName(platform_name)
    properties = {}
    if platform_name == "CUDA":
        properties = {"Precision": precision, "DeviceIndex": "0", "UseCpuPme": "false", "DeterministicForces": "true"}
    system, _, nonbonded = benchmark.prepare(model)
    with np.load(frame, allow_pickle=False) as saved:
        positions, box = saved["positions"], saved["box"]
    for key, array in (("positions", positions), ("box", box)):
        benchmark.require(hashlib.sha256(array.tobytes()).hexdigest() == FRAME_ARRAYS[key], f"different {key}")
    system.setDefaultPeriodicBoxVectors(*(np.diag(box) * unit.nanometer))
    integrator = mm.VerletIntegrator(1 * unit.femtosecond)
    context = mm.Context(system, integrator, platform, properties)
    active = {key: platform.getPropertyValue(context, key) for key in properties}
    benchmark.require(context.getPlatform().getName() == platform_name and active == properties, "platform differs")
    # Projecting constraints here would move the saved force-reference coordinates.
    context.setPositions(positions * unit.nanometer)
    state = context.getState(getForces=True)
    force = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    alpha, *mesh = nonbonded.getPMEParametersInContext(context)
    benchmark.require(mesh == list(GRID) and abs(alpha - 4.5) < 1e-6, "unexpected effective PME parameters")
    benchmark.require(force.shape == (266965, 3) and np.isfinite(force).all(), "invalid force array")
    path = output / f"{platform_name.lower()}-{precision}.npy"
    with path.open("xb") as stream:
        np.save(stream, force, allow_pickle=False)
    emit("STATIC_FORCE", {"platform": platform_name, "precision": precision, "properties": active,
                          "mesh": mesh, "alpha_per_nm": alpha, "file": path.name, "sha256": benchmark.sha(path),
                          "components": force.size, "unit": "kJ/mol/nm", "frame_arrays_sha256": FRAME_ARRAYS})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("frame", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--reference-only", action="store_true", help="locally preflight the saved frame and force path")
    args = parser.parse_args()
    benchmark.require(benchmark.sha(Path(benchmark.__file__)) == WORKLOAD_SHA, "benchmark worker differs")
    benchmark.require(mm.version.version == "8.6.1.dev-b399af4", "OpenMM version differs")
    benchmark.MESH = GRID
    args.output.mkdir(exist_ok=True, parents=True)
    if args.reference_only:
        static_force(args.model, args.frame, args.output, "Reference", "double")
        return
    gpu = subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version,memory.total",
                                   "--format=csv,noheader,nounits"], text=True).strip()
    benchmark.require("RTX PRO 6000" in gpu and "\n" not in gpu, "expected one RTX PRO 6000")
    emit("DEVICE", {"gpu": gpu, "openmm": mm.version.version, "numpy": np.__version__,
                    "worker_sha256": benchmark.sha(Path(__file__)), "benchmark_sha256": WORKLOAD_SHA})
    static_force(args.model, args.frame, args.output, "CUDA", "mixed")
    for temp, seed in ((310.15, 137), (330.0, 1391)):
        emit("BENCHMARK_ARM", benchmark.arm(args.model, temp, seed))
    static_force(args.model, args.frame, args.output, "CUDA", "double")
    emit("FINER_COMPLETE", {"temperatures_k": [310.15, 330.0], "timing_precision": "mixed"})


if __name__ == "__main__":
    main()
