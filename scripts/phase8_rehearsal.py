#!/usr/bin/env python3
"""Exercise the local CPU study workflow with the committed 342-atom water control."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tarfile

from phase5_recovery_probe import call, probe
from phase7_pilot_readout import readout
from study_attempt import publish, require, sha
from study_backup import backup_segments, copy_chain


FIXTURE = Path(__file__).resolve().parents[1] / "tests/data/phase5-recovery/water.tar.xz"


def rehearse(work, binaries):
    worker, reader, monitor = [(binaries / name).resolve(strict=True) for name in
                               ("study_segment", "study_core_rmsd", "study_pilot_monitor")]
    work = work.resolve()
    work.mkdir(mode=0o700)
    with tarfile.open(FIXTURE, "r:xz") as archive:
        for name in ("water.toml", "matrix.csv", "tip3p.prmtop", "water.inpcrd"):
            (work / name).write_bytes(archive.extractfile(name).read())
    # Three bonded atoms give the structural reader a noncollinear fit on one water molecule.
    selection = work / "selection.txt"
    selection.write_text("1\n2\n3\n")
    spec = call("specification", worker, work / "water.toml", work / "tip3p.prmtop",
                work / "water.inpcrd", selection, "--matrix", work / "matrix.csv",
                "--stage", "screen", "--protein", "recovery_water", "--condition", "physiologic",
                "--replicate-seed", "1", "--ensemble", "nvt", "--backend", "cpu",
                "--temperature-k", "310.15", "--timestep-fs", "2", "--frame-every", "4",
                "--total-steps", "12", "--wall-seconds", "120", "--address-space-mib", "4096",
                "--file-limit-mib", "128")
    spec_file = work / "spec.json"
    publish(spec_file, spec)
    live, backup, restored = [work / name for name in ("live", "backup", "restored")]
    recovery = probe(worker, spec_file, sha(spec_file), [4], live, backup)
    require(recovery["passed"], "continuous, split or restored outputs differ")
    terminal = recovery["segment_pins"][-1]
    copy_chain(backup_segments(backup, terminal), restored, terminal)
    segments = backup_segments(restored, terminal)
    diagnostics = readout(restored, terminal, monitor)
    require(diagnostics["backup"]["run_complete"] and diagnostics["diagnostics"]["steps"] == 12
            and diagnostics["diagnostics"]["temperature_disposition"] == "insufficient_duration",
            "unexpected monitoring result")
    reader_pin = sha(reader)
    structural = json.loads(subprocess.check_output([reader, "4", "2", *segments]))
    control = json.loads(subprocess.check_output([reader, "4", "2", live / "uninterrupted"]))
    frames = structural["frames"]
    require(sha(reader) == reader_pin and structural == control and structural["atoms"] == 342
            and structural["selected_atoms"] == 3 and [f["step"] for f in frames] == [4, 8, 12]
            and all(math.isclose(f["time_ps"], f["step"] * .002, rel_tol=1e-7)
                    and math.isfinite(f["rmsd_angstrom"]) for f in frames),
            "restored structural report differs from the continuous control or frame schedule")
    report = {"kind": "phase8-water-engineering-rehearsal-v1", "fixture_sha256": sha(FIXTURE),
              "spec_sha256": sha(spec_file), "worker_sha256": spec["worker_sha256"],
              "reader_sha256": reader_pin, "terminal_record_sha256": terminal,
              "recovery_report_sha256": sha(live / "comparison.json"), "monitoring": diagnostics,
              "structural": structural, "qualified_scientific_pilots": 0}
    publish(work / "rehearsal.json", report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="new directory for the inputs, attempts, backups and results")
    parser.add_argument("--bin-dir", type=Path, required=True, help="directory containing the three built examples")
    args = parser.parse_args()
    result = rehearse(args.work, args.bin_dir)
    print(json.dumps({"status": "ok", "terminal_record_sha256": result["terminal_record_sha256"]}))
