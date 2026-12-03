#!/usr/bin/env python3
"""Compare a pinned Phase 5 cell across process restarts and a local backup/restore."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

from study_attempt import canonical, read, require, sha, sync_dir
from study_backup import copy_chain, copy_segment, verify_backup

RUNNER = Path(__file__).resolve().with_name("study_attempt.py")


def call(*args):
    result = subprocess.run([sys.executable, "-B", RUNNER, *args], capture_output=True)
    if result.returncode:
        raise ValueError(f"runner exited {result.returncode}: {result.stdout.decode()} {result.stderr.decode()}")
    return json.loads(result.stdout)


def read_core_rmsd(reader, segment):
    """Read frames using the sealed cadence in steps and native timestep in fs."""
    cadence = read(segment / "spec.json")["frame_every"]
    timestep_fs = read(segment / "native.json")["timestep_fs"]
    return json.loads(subprocess.check_output(
        [reader, str(cadence), str(timestep_fs), segment], text=True,
    ))


def series_hash(paths):
    hasher = hashlib.sha256()
    for path in paths:
        with path.open("rb") as stream:
            for data in iter(lambda:stream.read(1024**2), b""):
                hasher.update(data)
    return hasher.hexdigest()


def gpu_sample_hash(paths):
    """Device call counters start afresh in every process and are verified per segment."""
    hasher = hashlib.sha256()
    for path in paths:
        with path.open() as stream:
            for line in stream:
                sample = json.loads(line)
                del sample["device"]
                hasher.update(canonical(sample))
    return hasher.hexdigest()


def probe(worker, spec_path, pin, split_steps, root, backup):
    require(sha(spec_path) == pin, "specification differs from supplied pin")
    spec = read(spec_path)
    end = spec["total_steps"]
    require(split_steps and split_steps == sorted(set(split_steps)) and 0 < split_steps[0] <= split_steps[-1] < end,
            "supply increasing interior split steps")
    require(not backup.resolve().is_relative_to(root.resolve()) and not root.resolve().is_relative_to(backup.resolve()),
            "backup and live directories must be separate")
    require(not backup.exists(), "backup destination already exists")
    root.mkdir(mode=0o700)
    roots, receipts = [], []
    for index, step in enumerate([*split_steps, end]):
        attempt = root/f"segment-{index+1}"
        parent = ["--parent", roots[-1], "--parent-sha256", receipts[-1]] if roots else []
        result = call("run",worker,spec_path,attempt,"--spec-sha256",pin,"--end",str(step),*parent)
        roots.append(attempt)
        receipts.append(result["attempt_sha256"])
    chain = call("verify-chain",worker,*roots,"--record-sha256",receipts[-1])
    require(chain["run_complete"], "segment chain incomplete")
    full = root/"uninterrupted"
    direct = call("run",worker,spec_path,full,"--spec-sha256",pin,"--end",str(end))
    require(call("verify-chain",worker,full,"--record-sha256",direct["attempt_sha256"])["run_complete"],
            "uninterrupted control incomplete")
    comparisons = {}
    for filename in ("samples.jsonl","segment.trr","checkpoint.json"):
        compared = roots[-1:] if filename == "checkpoint.json" else roots
        comparisons[filename] = {"segmented_sha256":series_hash([r/filename for r in compared]),
                                 "uninterrupted_sha256":sha(full/filename)}
    if spec["backend"] == "strict-gpu":
        comparisons["samples.jsonl"] = {
            "scope": "all physical samples and proposals after per-segment verification of strict device counters",
            "raw_bytes": comparisons["samples.jsonl"],
            "segmented_sha256": gpu_sample_hash([root/"samples.jsonl" for root in roots]),
            "uninterrupted_sha256": gpu_sample_hash([full/"samples.jsonl"]),
        }
    accepted = rejected = 0
    max_error = 0.0
    with (full/"samples.jsonl").open() as samples:
        for line in samples:
            sample = json.loads(line)
            max_error = max(max_error, sample["constraint_error"])
            if sample["trial"] is not None:
                if sample["trial"]["accepted"]:
                    accepted += 1
                else:
                    rejected += 1
    # Advance the restored prefix before making the original last segment available in it.
    recovered = root/"restore"
    recovered.mkdir()
    copy_chain(roots, backup, receipts[-1])
    archived = verify_backup(backup, receipts[-1])
    restored_prefix = []
    for attempt, receipt in zip(roots[:-1], receipts[:-1]):
        destination = recovered/attempt.name
        copy_segment(backup/attempt.name, destination, receipt)
        restored_prefix.append(destination)
    sync_dir(recovered)
    continued = recovered/"continued"
    resume = call("resume", worker, restored_prefix[-1], continued,
                  "--parent-sha256", receipts[-2], "--end", str(end))
    continued_chain = call("verify-chain", worker, *restored_prefix, continued,
                           "--record-sha256", resume["attempt_sha256"])
    identical = {name: sha(continued/name) == sha(roots[-1]/name) for name in comparisons}
    copy_segment(backup/roots[-1].name, recovered/roots[-1].name, receipts[-1])
    sync_dir(recovered)
    sync_dir(recovered.parent)
    restored = call("verify-chain",worker,*[recovered/a.name for a in roots],"--record-sha256",receipts[-1])
    records = [read(a/"attempt.json") for a in [*roots,full]]
    report = {"schema_version":1,"scope":"local engineering recovery","spec_sha256":pin,"worker_sha256":sha(worker),
              "runner_sha256":sha(RUNNER),"probe_sha256":sha(Path(__file__)),"source_cell":read(full/"cell.json")["source_cell"],
              "native":read(full/"native.json"),"split_steps":split_steps,"segment_pins":receipts,
              "uninterrupted_pin":direct["attempt_sha256"],"comparisons":comparisons,
              "backup_integrity":archived, "backup_restore":restored,
              "backup_continuation":{"chain":continued_chain,"parent_sha256":receipts[-2],
                                     "record_sha256":resume["attempt_sha256"],"byte_identical":identical},
              "pressure_accepted":accepted,"pressure_rejected":rejected,
              "observed_max_constraint_error":max_error,
              "resources":[r["resource_use"] for r in records],"host":platform.machine()}
    report["passed"] = (archived["run_complete"] and restored["run_complete"] and continued_chain["run_complete"] and all(identical.values())
                        and all(v["segmented_sha256"] == v["uninterrupted_sha256"] for v in comparisons.values()))
    (root/"comparison.json").write_bytes(canonical(report))
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("worker","spec","work","backup"):
        p.add_argument(field,type=Path)
    p.add_argument("--spec-sha256",required=True)
    p.add_argument("--splits",nargs="+",type=int,required=True)
    args=p.parse_args()
    report=probe(args.worker.resolve(),args.spec.resolve(),args.spec_sha256,args.splits,args.work,args.backup)
    print(json.dumps(report,allow_nan=False))
    sys.exit(0 if report["passed"] else 1)
