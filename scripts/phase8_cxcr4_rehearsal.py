#!/usr/bin/env python3
"""Run the eight-step CPU reference CXCR4 recovery rehearsal in a fresh directory."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from phase5_recovery_probe import call, probe
from phase6_design import DESIGNS, MANUSCRIPT, screen_streams
from study_attempt import canonical, digest, publish, read, require, sha, snapshot
from study_backup import backup_segments, copy_chain

ROOT = Path(__file__).resolve().parents[1]
GATES = ROOT / "research-results/20261030-sod3-cxcr4/gates"
BASE = "57330f3f2f389d56c64b0294565649f1bf1ffdd6"
READOUT = Path(__file__).with_name("phase8_cxcr4_readout.py")
MATRIX, MATRIX_PIN = DESIGNS[MANUSCRIPT]
STUDY = ROOT / "examples/study_panel_manuscript_v1.toml"


def native_build(tools):
    sources = ["Cargo.toml", "Cargo.lock", "build.rs", ".cargo", "src", "examples",
               "gumol-core", "gumol-input", "gumol-sim", "gumol-gpu"]
    def command(*args):
        return subprocess.check_output(args, cwd=ROOT, text=True).strip()
    require(not command("git", "diff", "--name-only", BASE, "--", *sources)
            and not command("git", "ls-files", "--others", "--exclude-standard", "--", *sources),
            "native sources differ from the pinned build")
    argv = ["cargo", "build", "--locked", "--offline", "--release", "-p", "gumol", "--features", "pme",
            "--example", "study_segment", "--example", "study_core_rmsd", "--message-format=json"]
    tools.mkdir()
    for line in command(*argv).splitlines():
        artifact = json.loads(line)
        if artifact.get("executable") and artifact["target"]["name"] in ("study_segment", "study_core_rmsd"):
            shutil.copy2(artifact["executable"], tools / artifact["target"]["name"])
    return {"native_revision": BASE, "checkout_revision": command("git", "rev-parse", "HEAD"),
            "argv": argv, "rustc": command("rustc", "-Vv"), "cargo": command("cargo", "-V"),
            "cargo_lock_sha256": sha(ROOT / "Cargo.lock"),
            "worker_sha256": sha(tools / "study_segment"), "reader_sha256": sha(tools / "study_core_rmsd")}


def declare(work, inputs, pins, worker, replica):
    cell = dict(protein="CXCR4", construct="reference", temperature_K="310.15", replicate=replica)
    origin = dict(kind="phase6-synthetic-origin-v1", accepted=True, cell=cell, model_start=41001,
                  scope="Eight-step local CPU engineering rehearsal", topology_sha256=pins["topology"],
                  coordinates_sha256=pins["coordinates"], matrix_sha256=MATRIX_PIN, **screen_streams(cell, MANUSCRIPT))
    declaration = work / f"origin-{replica}.json"
    publish(declaration, origin)
    spec = call("specification", worker, STUDY, inputs / "system.prmtop", inputs / "system.inpcrd",
                inputs / "selections", "--matrix", MATRIX, "--origin", declaration, "--origin-sha256", sha(declaration),
                "--stage", "screen", "--protein", "CXCR4_reference", "--condition", "physiologic",
                "--replicate-seed", str(replica), "--ensemble", "nvt", "--backend", "cpu",
                "--temperature-k", "310.15", "--timestep-fs", "2", "--frame-every", "2",
                "--total-steps", "8", "--wall-seconds", "1200", "--address-space-mib", "16384", "--file-limit-mib", "1024")
    spec_path = work / f"spec-{replica}.json"
    publish(spec_path, spec)
    return spec_path, sha(declaration)


def readout(restored, custody, pin, tools):
    return subprocess.run([sys.executable, "-B", READOUT, restored, custody, "--sha256", pin,
                           "--bin-dir", tools], cwd=restored, capture_output=True, text=True)


def rehearse(work, model, other):
    work = work.absolute()
    work.mkdir(mode=0o700)
    tools = work / "tools"
    build = native_build(tools)
    worker = tools / "study_segment"
    bench = read(GATES / "20261128/reference-throughput/spec.json")
    pins = {key: bench["inputs"][key]["sha256"] for key in ("topology", "coordinates", "selections")}
    earlier = read(GATES / "20261122/phase-04-cxcr4/membranes/conditioned/CXCR4_reference-41001/conditioning.json")
    other_pin = sha(other)
    require(other_pin == earlier["coordinates_sha256"] != pins["coordinates"]
            and earlier["topology_sha256"] == pins["topology"], "wrong coordinate-control input")
    producer = work / "producer"
    producer.mkdir()
    live, backup, restored = producer / "live", producer / "backup", work / "restored"
    with tempfile.TemporaryDirectory(dir=work, prefix="initial-") as stage:
        inputs = Path(stage)
        for role, filename in (("topology","system.prmtop"), ("coordinates","system.inpcrd"), ("selections","selections")):
            snapshot(model / filename, inputs / filename, pins[role])
        spec, origin_pin = declare(work, inputs, pins, worker, 1)
        recovery = probe(worker, spec, sha(spec), [4], live, backup)
        require(recovery["passed"], "restart or restored continuation differs")
        donor_spec, _ = declare(work, inputs, pins, worker, 2)
        donor = work / "other-replica"
        donor_receipt = call("run", worker, donor_spec, donor, "--spec-sha256", sha(donor_spec), "--end", "4")
        call("verify-chain", worker, donor, "--record-sha256", donor_receipt["attempt_sha256"])
    terminal = recovery["segment_pins"][-1]
    copy_chain(backup_segments(backup, terminal), restored, terminal)
    control = json.loads(subprocess.check_output([tools / "study_core_rmsd", "2", "2", live / "uninterrupted"]))
    custody = work / "custody.json"
    publish(custody, dict(kind="phase8-cxcr4-rehearsal-custody-v1", build=build, origin_sha256=origin_pin,
                          spec_sha256=sha(spec), terminal_record_sha256=terminal,
                          control_measurements_sha256=digest(canonical(control))))
    pin = sha(custody)
    # Keep the original run and backup out of reach at their declared paths during replay.
    producer.rename(work / "retained")
    good = readout(restored, custody, pin, tools)
    require(good.returncode == 0, good.stdout + good.stderr)
    result = json.loads(good.stdout)
    rejections = {}
    donor_trr = donor / "segment.trr"
    for filename, replacement in (("system.inpcrd", other), ("segment.trr", donor_trr)):
        with tempfile.TemporaryDirectory(dir=work) as sandbox:
            damaged = Path(sandbox) / "restored"
            shutil.copytree(restored, damaged, copy_function=os.link)
            target = damaged / "segment-1" / filename
            original = sha(target)
            require(original != sha(replacement), "substitute is identical to original")
            target.unlink()
            shutil.copyfile(replacement, target)
            rejected = readout(damaged, custody, pin, tools)
            error = json.loads(rejected.stdout)
            require(rejected.returncode == 1 and error == {"status":"error", "error":"artifact identity mismatch"},
                    f"unexpected {filename} rejection: {error}")
            rejections[filename] = dict(original_sha256=original, substitute_sha256=sha(target),
                                        exit_code=rejected.returncode, **error)
    final = readout(restored, custody, pin, tools)
    require(final.returncode == 0 and final.stdout == good.stdout, "genuine replay changed after substitutions")
    from phase8_cxcr4_readout import csv_table
    publish(work / "rmsd.json", result)
    (work / "rmsd.csv").write_text(csv_table(result))
    receipt = dict(kind="phase8-cxcr4-engineering-rehearsal-v1", status="passed", screen_eligible=False,
                   qualified_scientific_pilots=0, cloud_compute_usd=0, custody_sha256=pin,
                   table_sha256=sha(work / "rmsd.csv"), readout_sha256=sha(work / "rmsd.json"),
                   uninterrupted_sha256=recovery["uninterrupted_pin"], comparisons=recovery["comparisons"],
                   restored_continuation=recovery["backup_continuation"], rejections=rejections,
                   donor=dict(replicate=2, start=0, end=4, record_sha256=donor_receipt["attempt_sha256"]),
                   producer_sha256=sha(Path(__file__)), readout_script_sha256=sha(READOUT))
    publish(work / "rehearsal.json", receipt)
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "model", "other_coordinates"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(json.dumps(rehearse(args.work, args.model, args.other_coordinates), allow_nan=False))
