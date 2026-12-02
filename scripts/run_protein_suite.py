#!/usr/bin/env python3
"""Unified verification and throughput runner for Gumol's three protein tiers (Villin, SOD3, CXCR4)."""
import argparse
import csv
import io
import json
import lzma
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import time

import numpy as np
from tqdm import tqdm

ROOT = Path(__file__).resolve().parents[1]
PHASE3 = ROOT / "research-results/20261030-sod3-cxcr4/gates/20261108/phase-03-sod3"
PHASE6 = ROOT / "research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis"
PHASE7_QUAL = ROOT / "research-results/20261030-sod3-cxcr4/gates/20261126/phase-07-qualification"
PREP_GATE = ROOT / "research-results/20261030-sod3-cxcr4/gates/20261128/prepared-endpoints"

for p in (ROOT / "scripts", PHASE3, PHASE6, PHASE7_QUAL, PREP_GATE):
    sys.path.insert(0, str(p))


def run_villin(work: Path, bin_dir: Path, backend: str, threads: int, steps: int = 200) -> dict:
    from openmm import unit  # noqa: F401
    sys.path.insert(0, str(ROOT / "research-results/20261030-sod3-cxcr4"))
    import validate_villin_xml_amber as fixture

    work.mkdir(parents=True, exist_ok=True)
    gumol_bin = (bin_dir / "gumol").resolve(strict=True)
    probe_bin = (bin_dir / "examples/phase2_pme_configured_virial").resolve(strict=True)

    fixture.OUT = work
    with (work / "preparation.json").open("w") as stream:
        old_stdout = sys.stdout
        sys.stdout = stream
        try:
            fixture.prepare()
        finally:
            sys.stdout = old_stdout
    shutil.copyfile(fixture.PDB, work / "villin.pdb")
    fixture.reference(0, "1e-10", False)

    env = os.environ.copy()
    env["RAYON_NUM_THREADS"] = str(threads)
    with (work / "gumol-0.stdout").open("w") as out, (work / "static.stderr").open("w") as err:
        subprocess.run([probe_bin, work / "villin.prmtop", work / "frame0.inpcrd", "1e-9"], env=env, stdout=out, stderr=err, check=True)
    energy, forces = fixture.gumol_output(0)
    with np.load(work / "reference-0-1e-10.npz") as ref:
        ref_energy = float(ref["energy"])
        f_cmp = fixture.force_check(forces, ref["forces"], 0.01, 1e-4)
    e_err = abs(energy - ref_energy)
    e_lim = 0.01 + 1e-5 * abs(ref_energy)
    if e_err > e_lim or f_cmp["components_over_limit"]:
        raise RuntimeError(f"Villin static parity failed: energy_err={e_err}, forces={f_cmp}")

    run_dir = work / "run"
    run_dir.mkdir()
    for name in ("run.toml", "backbone.toml"):
        shutil.copyfile(ROOT / "examples/villin-cpu" / name, run_dir / name)
    cmd = [str(gumol_bin), "--steps", str(steps), "--output-format", "json"]
    if backend == "strict-gpu":
        cmd.extend(["--gpu", "--require-gpu", "--require-gpu-coulomb"])
    cmd.append("run.toml")

    t0 = time.perf_counter()
    res = subprocess.run(cmd, cwd=run_dir, env=env, capture_output=True, text=True, check=True)
    wall_s = time.perf_counter() - t0
    cli = json.loads(res.stdout)
    if cli["status"] != "ok" or cli["completed_steps"] != steps:
        raise RuntimeError(f"Villin MD failed: {cli}")
    if backend == "strict-gpu" and not cli.get("gpu_active"):
        raise RuntimeError(f"Expected active GPU on Villin: {cli}")

    ns_per_day = float(cli["physical_time_fs"]) * 1e-6 * 86400.0 / wall_s
    return {
        "system": "Villin_N68H",
        "backend": backend,
        "threads": threads,
        "atoms": int(cli["atoms"]),
        "steps": int(steps),
        "wall_seconds": wall_s,
        "seconds_per_step": wall_s / steps,
        "ns_per_day": ns_per_day,
        "force_rms_error_kj_mol_nm": float(f_cmp["rms_error"]),
        "energy_error_kj_mol": float(e_err),
        "gpu_active": bool(cli.get("gpu_active", False)),
        "passed": True,
    }


def run_sod3(work: Path, bin_dir: Path, backend: str, threads: int, constructs=("SOD3_reference", "SOD3_C195S_mature")) -> list[dict]:
    from openmm import app, unit
    import check_sod3_imaging as imaging
    from compare_solvated_static import compare
    from condition_disulfides import minimize as minimize_disulfides
    from relax_solvent import write_restart

    work.mkdir(parents=True, exist_ok=True)
    gumol_bin = (bin_dir / "gumol").resolve(strict=True)
    singlepoint_bin = (bin_dir / "examples/phase3_amber_singlepoint").resolve(strict=True)
    reader_bin = (bin_dir / "examples/study_core_rmsd").resolve(strict=True)

    env = os.environ.copy()
    env["RAYON_NUM_THREADS"] = str(threads)
    env["OPENMM_CPU_THREADS"] = str(min(threads, 4))

    selection_bytes = (PHASE3 / "solvated-panel/atom-selections.tsv").read_bytes()
    core_rows = [r for r in csv.DictReader(selection_bytes.decode().splitlines(), delimiter="\t") if r["selection"] == "core_backbone"]

    outputs = []
    for label in tqdm(constructs, desc="sod3-constructs"):
        t0 = time.perf_counter()
        pkg = work / label
        subprocess.run([sys.executable, "-B", str(PHASE3 / "build_solvated_panel.py"), label, str(pkg)], env=env, check=True)
        val_out = json.loads(subprocess.check_output([gumol_bin, "--validate", "--output-format", "json", pkg / "import.toml"], text=True))
        if val_out["status"] != "ok":
            raise RuntimeError(f"SOD3 validate failed: {val_out}")

        sp_log = work / f"{label}-singlepoint.log"
        sp_forces = work / f"{label}-forces.txt"
        t_sp = time.perf_counter()
        with sp_log.open("w") as out_f:
            subprocess.run([singlepoint_bin, pkg / "import.toml", sp_forces], env=env, stdout=out_f, stderr=subprocess.STDOUT, check=True)
        sp_wall = time.perf_counter() - t_sp
        static_cmp = compare(pkg, sp_log, sp_forces, matched_pme=True)
        if not static_cmp["screen_pass"]:
            raise RuntimeError(f"SOD3 static screen failed: {static_cmp}")

        solute_rows = list(csv.DictReader((pkg / "solute-atoms.tsv").read_text().splitlines(), delimiter="\t"))
        mobile = [
            int(r["amber_index"]) - 1
            for r in solute_rows
            if r["chain"] in ("B", "C") and r["mature_or_hetero"] in ("107", "189") and r["template"] == "CYX" and r["atom"] in ("CB", "HB2", "HB3", "SG")
        ]
        crd = app.AmberInpcrdFile(str(pkg / "system.inpcrd"))
        xyz = crd.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        box = np.diag(np.asarray(crd.getBoxVectors().value_in_unit(unit.angstrom)))
        saved_mobile, _ = minimize_disulfides(pkg / "system.prmtop", xyz, box, mobile)
        patched_xyz = xyz.copy()
        patched_xyz[mobile] = saved_mobile

        img_dir = work / f"{label}-imaging"
        img_dir.mkdir()
        write_restart(img_dir / "system.inpcrd", patched_xyz, np.diag(box))
        (img_dir / "system.prmtop").symlink_to((pkg / "system.prmtop").resolve())
        sizes = imaging.dimer_sizes(pkg / "system.prmtop")
        ids, anchors = imaging.selected_core(label, (pkg / "solute-atoms.tsv").read_bytes(), core_rows, sizes)
        (img_dir / "selections").write_text("".join(f"{i}\n" for i in ids))
        (img_dir / "anchors.json").write_text(json.dumps(anchors))
        (img_dir / "attempt.json").write_text('{"start":0,"end":1}')
        imaging.write_frame(img_dir / "segment.trr", patched_xyz, 1, np.diag(box))
        frame_res = imaging.read_frames([reader_bin, "1", "1", "--sod3-anchors", img_dir / "anchors.json", img_dir])

        md_gpu_active = False
        md_step_s = sp_wall
        if backend == "strict-gpu":
            md_dir = work / f"{label}-gpu-md"
            md_dir.mkdir()
            (md_dir / "system.prmtop").symlink_to((pkg / "system.prmtop").resolve())
            write_restart(md_dir / "relaxed.inpcrd", patched_xyz, np.diag(box))
            (md_dir / "gpu.toml").write_text(
                '[input]\nversion = 1\n[[systems]]\namber_prmtop = "system.prmtop"\namber_inpcrd = "relaxed.inpcrd"\n'
                'amber_cutoff = "10 A"\namber_coulomb = "pme"\namber_ewald_accuracy = 1e-8\namber_pme_spacing = "0.75 A"\namber_pme_order = 6\n'
                'velocities = {init = "310.15 K", seed = 42001}\n[[simulations]]\nnsteps = 4\n'
                '[simulations.propagator]\ntype = "MolecularDynamics"\ntimestep = "1 fs"\nintegrator = {type = "VelocityVerlet"}\n'
                'thermostat = {type = "CSVR", temperature = "310.15 K", timestep = 100, seed = 42002}\n'
            )
            t_md = time.perf_counter()
            md_res = subprocess.run(
                [str(gumol_bin), "--gpu", "--require-gpu", "--require-gpu-coulomb", "--output-format", "json", "gpu.toml"],
                cwd=md_dir, env=env, capture_output=True, text=True, check=True,
            )
            md_wall = time.perf_counter() - t_md
            md_cli = json.loads(md_res.stdout)
            if md_cli["status"] != "ok" or not md_cli.get("gpu_active"):
                raise RuntimeError(f"SOD3 strict-GPU run failed: {md_cli}")
            md_gpu_active = True
            md_step_s = md_wall / 4.0
            shutil.rmtree(md_dir)

        sp_forces.unlink(missing_ok=True)
        shutil.rmtree(img_dir)
        shutil.rmtree(pkg)

        outputs.append({
            "system": "SOD3_C195S" if "C195S" in label else label,
            "backend": backend,
            "threads": threads,
            "atoms": int(val_out["atoms"]),
            "selected_core_atoms": int(frame_res["selected_atoms"]),
            "singlepoint_seconds": sp_wall,
            "seconds_per_step": md_step_s,
            "force_rms_error_kj_mol_nm": float(static_cmp["rms_force_component_error_kJ_mol_nm"]),
            "energy_error_kj_mol_atom": abs(float(static_cmp["delta_energy_kJ_mol_atom"])),
            "gpu_active": md_gpu_active,
            "passed": True,
            "wall_seconds": time.perf_counter() - t0,
        })
    return outputs


def run_cxcr4(
    work: Path, bin_dir: Path, backend: str, threads: int, pme_spacing: float = 0.5,
    steps: int = 8, *, constructs=("CXCR4_reference", "CXCR4_E343K"), target_host=None,
    verify_restart: bool = True,
) -> list[dict]:
    from phase5_membrane_preflight import MEMBRANES, prepared_model
    from phase5_recovery_probe import call, probe
    from phase6_design import DESIGNS, MANUSCRIPT, screen_streams
    from study_attempt import publish, require, sha

    work.mkdir(parents=True, exist_ok=True)
    worker_forces = (bin_dir / "examples/study_endpoint_forces").resolve(strict=True)
    worker_seg = (bin_dir / "examples/study_segment").resolve(strict=True)
    reader_rmsd = (bin_dir / "examples/study_core_rmsd").resolve(strict=True)
    study_toml = ROOT / "examples/study_panel_manuscript_v1.toml"
    matrix, matrix_pin = DESIGNS[MANUSCRIPT]

    os.environ["RAYON_NUM_THREADS"] = str(threads)
    if pme_spacing != 0.5:
        os.environ["GUMOL_STUDY_PME_SPACING"] = str(pme_spacing)
    else:
        os.environ.pop("GUMOL_STUDY_PME_SPACING", None)

    outputs = []
    targets = [
        ("CXCR4_reference", "reference", 41001, "a32828f562c5d1a6844aeafe63f42e0a37b6350c8da63741f14a58ce5c9b3330"),
        ("CXCR4_E343K", "E343K", 41001, "d6566a323441f7c9ac4b8ba84f0dd0f8eda924fb8ae475534455c137526ec6ca"),
    ]
    half = max(2, (steps // 2 // 2) * 2)
    total = half * 2
    unknown = set(constructs).difference(target[0] for target in targets)
    if unknown:
        raise ValueError(f"Unsupported CXCR4 constructs: {sorted(unknown)}")
    selected = [target for target in targets if target[0] in constructs]
    for protein, construct_short, start_id, startup_pin in tqdm(selected, desc="cxcr4-constructs"):
        t0 = time.perf_counter()
        cdir = work / protein
        stage = cdir / "inputs"
        stage.mkdir(parents=True)
        proof = prepared_model(protein, start_id)
        label = proof["model"]
        archive_name = protein.removeprefix("CXCR4_") + ".tar.xz"
        raw = (MEMBRANES / archive_name).read_bytes()
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:xz") as archive:
            with archive.extractfile(f"{label}/system.prmtop") as src, (stage / "system.prmtop").open("xb") as dst:
                shutil.copyfileobj(src, dst)
            with archive.extractfile(f"{label}/tm-amber-indices.txt") as src, (stage / "selections").open("xb") as dst:
                shutil.copyfileobj(src, dst)
        cond_dir = MEMBRANES / "conditioned" / label
        with lzma.open(cond_dir / "conditioned.inpcrd.xz") as src, (stage / "system.inpcrd").open("xb") as dst:
            shutil.copyfileobj(src, dst)
        record = cond_dir / "cpu-startup.json"
        v_out = cdir / "verify-start"
        subprocess.run([worker_forces, "verify-start", stage, record, startup_pin, v_out], check=True)
        v_receipt = json.loads((v_out / "receipt.json").read_text())

        cell = dict(protein="CXCR4", construct=construct_short, temperature_K="310.15", replicate=1)
        origin = dict(
            kind="phase6-synthetic-origin-v1",
            accepted=True,
            cell=cell,
            model_start=start_id,
            scope="Segmented protein-suite verification",
            topology_sha256=proof["inputs_sha256"]["topology"],
            coordinates_sha256=proof["inputs_sha256"]["coordinates"],
            matrix_sha256=matrix_pin,
            **screen_streams(cell, MANUSCRIPT),
        )
        origin_path = cdir / "origin.json"
        publish(origin_path, origin)
        spec_args = [
            "specification", worker_seg, study_toml, stage / "system.prmtop", stage / "system.inpcrd", stage / "selections",
            "--matrix", matrix, "--origin", origin_path, "--origin-sha256", sha(origin_path),
            "--stage", "screen", "--protein", protein, "--condition", "physiologic",
            "--replicate-seed", "1", "--ensemble", "nvt", "--backend", backend,
            "--temperature-k", "310.15", "--timestep-fs", "2", "--frame-every", str(half),
            "--total-steps", str(total), "--wall-seconds", "3600", "--address-space-mib",
            "134217728" if backend == "strict-gpu" else "32768", "--file-limit-mib", "2048",
            "--rayon-threads", str(threads),
        ]
        if target_host is not None:
            spec_args.extend(("--target-host", target_host))
        spec = call(*spec_args)
        spec_path = cdir / "spec.json"
        publish(spec_path, spec)
        live = cdir / "live"
        if verify_restart:
            recovery = probe(worker_seg, spec_path, sha(spec_path), [half], live, cdir / "backup")
            require(recovery["passed"], f"{protein} restart/backup parity failed")
        else:
            live.mkdir()
            direct = call("run", worker_seg, spec_path, live / "uninterrupted", "--spec-sha256", sha(spec_path),
                          "--end", str(total))
            verified = call("verify-chain", worker_seg, live / "uninterrupted", "--record-sha256",
                            direct["attempt_sha256"])
            require(verified["run_complete"], f"{protein} uninterrupted run verification failed")

        unint_native = json.loads((live / "uninterrupted/native.json").read_text())
        loop_s = float(unint_native["timing_seconds"]["step_loop"])
        step_s = loop_s / total
        ns_per_day = (2.0 * 1e-6 * 86400.0) / step_s
        rmsd_out = json.loads(subprocess.check_output([reader_rmsd, str(half), str(half), cdir / "live/uninterrupted"], text=True))
        shutil.rmtree(stage)

        outputs.append({
            "system": protein,
            "backend": backend,
            "threads": threads,
            "pme_spacing_angstrom": pme_spacing,
            "atoms": int(v_receipt["atoms"]),
            "constraints": int(v_receipt["constraints"]),
            "steps": total,
            "loop_seconds": loop_s,
            "seconds_per_step": step_s,
            "ns_per_day": ns_per_day,
            "step_profile": (unint_native.get("step_loop_profile") or {}).get("sections", {}),
            "rmsd_angstrom": float(rmsd_out["frames"][-1]["rmsd_angstrom"]),
            "restart_byte_exact": bool(recovery["passed"]) if verify_restart else None,
            "passed": True,
            "wall_seconds": time.perf_counter() - t0,
        })
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tier", choices=("villin", "sod3", "cxcr4", "all"), default="all")
    parser.add_argument("--backend", choices=("cpu", "strict-gpu"), default="cpu")
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 4)
    parser.add_argument("--pme-spacing", type=float, default=0.5)
    parser.add_argument("--cxcr4-steps", type=int, default=4)
    parser.add_argument("--bin-dir", type=Path, default=ROOT / "target/release")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    out = args.output_dir.resolve()
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)

    summary = {"tier": args.tier, "backend": args.backend, "threads": args.threads, "results": []}
    if args.tier in ("villin", "all"):
        summary["results"].append(run_villin(out / "villin", args.bin_dir, args.backend, args.threads))
    if args.tier in ("sod3", "all"):
        summary["results"].extend(run_sod3(out / "sod3", args.bin_dir, args.backend, args.threads))
    if args.tier in ("cxcr4", "all"):
        summary["results"].extend(run_cxcr4(out / "cxcr4", args.bin_dir, args.backend, args.threads, args.pme_spacing, args.cxcr4_steps))

    (out / "suite_summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
