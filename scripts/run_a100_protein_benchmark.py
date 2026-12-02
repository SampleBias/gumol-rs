#!/usr/bin/env python3
"""Run bounded, strict A100 CXCR4 measurements with audited inputs and receipts."""
import argparse
import asyncio
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

from run_protein_suite import ROOT, run_cxcr4
from study_attempt import checkpoint_boundary, read, sha, verify_artifacts

REFERENCE = "CXCR4_reference"
E343K = "CXCR4_E343K"
PREPARATION_PIN = "d6566a323441f7c9ac4b8ba84f0dd0f8eda924fb8ae475534455c137526ec6ca"


def save_json(path, contents):
    with path.open("x") as stream:
        json.dump(contents, stream, indent=2, allow_nan=False)
        stream.write("\n")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate_hardware(hardware, atoms):
    require("A100" in hardware["model"] and hardware["compute_capability"] == 80
            and hardware["max_atoms"] >= atoms and hardware["coulomb_neighbors_feature"] is True,
            "the worker did not attest the expected A100 and Coulomb neighbor-list build")


def validate_counters(samples):
    require(bool(samples), "missing strict CUDA counters")
    for channel in ("pair", "coulomb"):
        previous = 0
        for sample in samples:
            calls, fallback, errors = sample[channel]
            require(calls > previous and fallback == errors == 0, f"invalid {channel} counters")
            previous = calls


def run_arm(work, binaries, construct, threads, steps, *, verify_restart=True):
    (result,) = run_cxcr4(work, binaries, "strict-gpu", threads, pme_spacing=0.5, steps=steps,
                          constructs=(construct,), target_host="a100", verify_restart=verify_restart)
    segment = work / construct / "live/uninterrupted"
    native = read(segment / "native.json")
    device = native["device"]
    validate_hardware(device["hardware"], native["atoms"])
    require(device["rayon_threads"] == threads and device["pme_spacing_angstrom"] == 0.5
            and native["end"] - native["start"] == steps and native["timestep_fs"] == 2
            and native["build"]["gpu"] and native["build"]["pme"]
            and (not verify_restart or result["restart_byte_exact"] is True),
            "unexpected native benchmark controls")
    samples = [json.loads(line)["device"] for line in (segment / "samples.jsonl").read_text().splitlines()]
    require(len(samples) == steps, "sample count differs from step count")
    validate_counters(samples)
    sections = native["step_loop_profile"]["sections"]
    per_step = {name: detail["seconds"] / steps for name, detail in sections.items()}
    for required in ("cpu_pme_mesh", "gpu_real_space_coulomb_path", "gpu_pair_path", "constraint_solver"):
        require(per_step[required] > 0, f"missing step profile for {required}")
    step_seconds = native["timing_seconds"]["step_loop"] / steps
    require(math.isfinite(step_seconds) and step_seconds > 0, "invalid native step loop duration")
    row = dict(arm=work.name, threads=threads, pme_spacing_angstrom=0.5, steps=steps,
               seconds_per_step=step_seconds, ns_per_day=native["timestep_fs"] * 0.0864 / step_seconds,
               cpu_pme_seconds=per_step["cpu_pme_mesh"], constraint_seconds=per_step["constraint_solver"],
               bonded_seconds=per_step.get("cpu_bonded_and_global_forces"))
    detail = dict(result=result, row=row, hardware=device["hardware"], native_timing=native["timing_seconds"],
                  section_seconds_per_step=per_step, terminal_device_counters=samples[-1],
                  trr_sha256=sha(segment / "segment.trr"), checkpoint_sha256=sha(segment / "checkpoint.json"))
    save_json(work / "arm.json", detail)
    print(json.dumps(dict(arm=work.name, hardware=device["hardware"]["model"], **{k: v for k, v in row.items() if k != "arm"})), flush=True)
    return row, segment, detail


def decode_frame(segment, output):
    sys.path.insert(0, str(ROOT / "research-results/20261030-sod3-cxcr4/gates/20261128/native-cxcr4"))
    from endpoint_reference import decode

    native = read(segment / "native.json")
    checkpoint = segment / "checkpoint.json"
    envelope = read(checkpoint)
    require(envelope["component"] == "constrained-nvt" and envelope["version"] == 1
            and hashlib.sha256(envelope["payload"].encode()).hexdigest() == envelope["sha256"],
            "unexpected constrained-NVT checkpoint envelope")
    state = json.loads(envelope["payload"])
    phase = state["phase"]
    q, cell = decode(phase["position_bits"]), decode(phase["cell_bits"])
    topology_sha = sha(segment / "system.prmtop")
    bundle_sha = sha(segment / "control.json")
    require(q.shape == (native["atoms"], 3) and cell.shape == (3, 3)
            and phase["cell_shape"] == "orthorhombic" and np.array_equal(cell, np.diag(cell.diagonal()))
            and int(phase["step"]) == native["end"] and phase["input_sha256"] == topology_sha
            and native["bundle_sha256"] == bundle_sha, "inconsistent checkpoint geometry or binding")
    frame = dict(preparation_sha256=PREPARATION_PIN, step=native["end"], cell_angstrom=cell.diagonal().tolist(),
                 sha256=dict(topology=topology_sha, coordinates=sha(segment / "system.inpcrd"), checkpoint=sha(checkpoint)),
                 positions_angstrom_le_f64_sha256=hashlib.sha256(q.astype("<f8").tobytes()).hexdigest(),
                 settings_bundle_sha256=bundle_sha)
    save_json(output / "frame.json", frame)
    return q / 10.0, cell / 10.0, frame


def load_audited_endpoint(work, segment, audit_path):
    audit = read(audit_path)
    record, spec = verify_artifacts(segment, audit["uninterrupted_pin"])
    native = read(segment / "native.json")
    expected_checkpoint = audit["comparisons"]["checkpoint.json"]["uninterrupted_sha256"]
    require(audit["passed"] and record["start"] == 0 and record["end"] == spec["total_steps"]
            and spec["protein"] == E343K and spec["ensemble"] == "nvt"
            and expected_checkpoint == record["files"]["checkpoint.json"]["sha256"],
            "the archived E343K endpoint lacks a matching successful replay audit")
    checkpoint_boundary(segment / "checkpoint.json", spec, native, record["end"])
    detail = dict(endpoint_step=record["end"], endpoint_source_backend=spec["backend"],
                  endpoint_source_restart_byte_exact=True, audit_sha256=sha(audit_path),
                  attempt_sha256=audit["uninterrupted_pin"], checkpoint_sha256=expected_checkpoint)
    save_json(work / "source-audit.json", detail)
    return detail


def measure_endpoint(work, binaries, segment, threads):
    from phase5_membrane_preflight import MEMBRANES

    q, cell, frame = decode_frame(segment, work)
    preparation = MEMBRANES / "conditioned/CXCR4_E343K-41001/cpu-startup.json"
    output = work / "gpu_measure"
    worker = binaries / "examples/study_endpoint_forces"
    env = os.environ.copy()
    env.update(RAYON_NUM_THREADS=str(threads), GUMOL_STUDY_PME_SPACING="0.5")
    subprocess.run([worker, "measure", segment, work / "frame.json", output, preparation, PREPARATION_PIN],
                   check=True, env=env)
    receipt = read(output / "receipt.json")
    validate_hardware(receipt["hardware"], receipt["atoms"])
    validate_counters(receipt["reads"])
    force_path = output / "forces-1.f64le"
    require(receipt["geometry_verified"] and receipt["checkpoint_sha256"] == frame["sha256"]["checkpoint"]
            and receipt["hardware"]["rayon_threads"] == threads
            and sha(force_path) == sha(output / "forces-2.f64le"), "native force controls, repeats or geometry did not match")
    forces = np.fromfile(force_path, dtype="<f8").reshape(q.shape)
    require(np.isfinite(forces).all(), "nonfinite native forces")
    return q, cell, forces


def openmm_reference(work, segment, q, cell, grid):
    import openmm as mm
    from openmm import app, unit
    from endpoint_reference import CLASSES, FORCE, GRIDS, LIMITS, context, reciprocal

    topology = app.AmberPrmtopFile(str(segment / "system.prmtop"))
    system = topology.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * unit.nanometer,
                                   constraints=None, rigidWater=False, removeCMMotion=False)
    require(sorted(type(f).__name__ for f in system.getForces()) == sorted(CLASSES)
            and system.getNumParticles() == len(q), "unexpected OpenMM Amber force inventory")
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    for force in system.getForces():
        force.setForceGroup(CLASSES.index(type(force).__name__))
    nb.setReciprocalSpaceForceGroup(4)
    ctx = context(system, nb, (64, 64, 64), q, cell)
    direct = ctx.getState(getForces=True, groups={0, 1, 2, 3}).getForces(asNumpy=True).value_in_unit(FORCE)
    calibration = ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(FORCE)
    del ctx
    charges = [nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(len(q))]
    masses = [system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(len(q))]
    with (work / "frame.npz").open("xb") as stream:
        np.savez(stream, q=q, cell=cell, direct=direct, masses=masses, charges=charges)
    info = dict(frame_sha256=sha(work / "frame.npz"), atoms=len(q), openmm=mm.version.version)
    split, _ = reciprocal(work, (64, 64, 64), info)
    error = float(np.max(np.abs(split - calibration)))
    require(error < 1e-8, f"split OpenMM force calibration failed: {error}")
    convergence = None
    coarse = None
    if grid is None:
        grid = GRIDS["fine"]
        print(f"Evaluating OpenMM Reference convergence mesh {GRIDS['coarse']}", flush=True)
        coarse, _ = reciprocal(work, GRIDS["coarse"], info)
        with (work / "openmm-reference-coarse.npy").open("xb") as stream:
            np.save(stream, coarse, allow_pickle=False)
    print(f"Evaluating OpenMM Reference comparison mesh {grid}", flush=True)
    forces, _ = reciprocal(work, grid, info)
    if coarse is not None:
        limits = read(LIMITS)["force_limits"]
        bound = limits["reference_force_convergence_absolute_kj_mol_nm"] + (
            limits["reference_force_convergence_relative"] * np.abs(forces))
        ratio = np.abs(coarse - forces) / bound
        convergence = dict(mesh=list(GRIDS["coarse"]), components_over_threshold=int(np.sum(ratio > 1)),
                           max_fraction_of_threshold=float(ratio.max()),
                           forces_sha256=sha(work / "openmm-reference-coarse.npy"))
    with (work / "openmm-reference.npy").open("xb") as stream:
        np.save(stream, forces, allow_pickle=False)
    save_json(work / "openmm-reference.json", dict(**info, mesh=grid, alpha_per_nm=4.5, platform="Reference",
              split_force_calibration_max_kj_mol_nm=error, forces_sha256=sha(work / "openmm-reference.npy"),
              convergence=convergence))
    return forces, grid, convergence


async def record_benchmarks(rows):
    import qualia

    table = qualia.table("protein-throughput-benchmarks")
    schema = await table.read()
    require(set(rows[0]) <= {column["name"] for column in schema["columns"]}, "comparison table schema differs")
    receipt = await table.write(rows, row_ids=[f"a100:{row['arm']}" for row in rows])
    await table.flush()
    return receipt


async def record_force(result, details):
    import qualia

    # Keep force-only evidence separate from the combined protein verification suite.
    table = qualia.table("a100-cxcr4-endpoint-force-checks", title="Strict CUDA endpoint force parity on the A100")
    convergence = result["reference_convergence"]
    convergence_status = ("not run" if convergence is None else
                          "failed" if convergence["components_over_threshold"] else "passed")
    row = {k: v for k, v in result.items() if k not in ("reference_convergence", "reference_grid")}
    row.update(system=E343K, platform="OpenMM Reference", native_backend="strict-gpu-a100",
               threads=details["threads"], endpoint_step=details["endpoint_step"],
               native_pme_spacing_angstrom=0.5, endpoint_source_backend=details["endpoint_source_backend"],
               reference_mesh="x".join(map(str, result["reference_grid"])),
               reference_convergence_status=convergence_status,
               endpoint_source_restart_byte_exact=details["endpoint_source_restart_byte_exact"])
    receipt = await table.write([row], row_ids=[f"a100-gpu:{E343K}:{row['reference_mesh']}"])
    await table.flush()
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("smoke", "ablation", "force"))
    parser.add_argument("--bin-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--threads", default=len(os.sched_getaffinity(0)), type=int)
    parser.add_argument("--steps", default=12, type=int)
    parser.add_argument("--no-qualia", action="store_true", help="write local receipts without publishing to Qualia")
    parser.add_argument("--audited-segment", type=Path,
                        help="measure the archived E343K NVT checkpoint instead of generating a new GPU endpoint")
    parser.add_argument("--reference-grid", nargs=3, type=int, metavar=("NX", "NY", "NZ"),
                        help="use a single diagnostic mesh instead of the documented convergence pair")
    args = parser.parse_args()
    out = args.output_dir.resolve()
    binaries = args.bin_dir.resolve(strict=True)
    require(args.steps >= 4 and args.steps % 4 == 0, "steps must be a multiple of four")
    out.mkdir(parents=True, exist_ok=True)
    if args.mode == "smoke":
        run_arm(out / "smoke", binaries, REFERENCE, 1, 4)
    elif args.mode == "ablation":
        require(args.threads > 1, "ablation requires more than one available worker")
        one, _, a = run_arm(out / "a100_1thread_pme05", binaries, REFERENCE, 1, args.steps, verify_restart=False)
        multi, _, b = run_arm(out / f"a100_{args.threads}thread_pme05", binaries, REFERENCE, args.threads, args.steps,
                              verify_restart=False)
        matched = dict(trajectory_byte_identical=a["trr_sha256"] == b["trr_sha256"],
                       speedup=multi["ns_per_day"] / one["ns_per_day"])
        save_json(out / "ablation.json", dict(comparison=matched, rows=[one, multi]))
        if not args.no_qualia:
            receipt = asyncio.run(record_benchmarks([one, multi]))
            save_json(out / "ablation.qualia.json", receipt)
        print(json.dumps(matched), flush=True)
    else:
        work = out / "e343k_force"
        if args.audited_segment is None:
            _, segment, _ = run_arm(work, binaries, E343K, args.threads, 4)
        else:
            work.mkdir()
            segment = args.audited_segment.resolve(strict=True)
        source = load_audited_endpoint(work, segment, segment.parent / "comparison.json")
        q, cell, native = measure_endpoint(work, binaries, segment, args.threads)
        print("Native force repeat passed; calculating same-frame OpenMM Reference", flush=True)
        grid_override = tuple(args.reference_grid) if args.reference_grid is not None else None
        ref, grid, convergence = openmm_reference(work, segment, q, cell, grid_override)
        error = np.abs(native - ref)
        limit = 0.01 + 1e-4 * np.abs(ref)
        over = int(np.sum(error > limit))
        converged = convergence is not None and convergence["components_over_threshold"] == 0
        result = dict(atoms=len(q), components=native.size, reference_grid=list(grid),
                      reference_scope="single-mesh diagnostic" if grid_override else "documented two-mesh protocol",
                      reference_convergence=convergence, force_gate_passed=converged and over == 0,
                      components_over_tolerance=over, energy_gate="not measured",
                      rms_component_error_kj_mol_nm=float(np.sqrt(np.mean(error**2))),
                      max_abs_component_error_kj_mol_nm=float(error.max()),
                      max_fraction_of_tolerance=float((error / limit).max()))
        save_json(work / "force-comparison.json", result)
        print(json.dumps(result), flush=True)
        if not args.no_qualia:
            receipt = asyncio.run(record_force(result, dict(threads=args.threads, **source)))
            save_json(work / "force-comparison.qualia.json", receipt)


if __name__ == "__main__":
    main()
