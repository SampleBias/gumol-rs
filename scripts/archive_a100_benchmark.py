#!/usr/bin/env python3
"""Copy exact A100 evidence receipts and force arrays from node-local scratch."""
import argparse
import json
from pathlib import Path
from shutil import copyfile

from study_attempt import sha


SEGMENT = ("attempt.json", "native.json", "control.json", "samples.jsonl", "cell.json", "stderr.log")


def archive(source, destination, mode, threads):
    arm_names = {
        "smoke": ("smoke",),
        "ablation": ("a100_1thread_pme05", f"a100_{threads}thread_pme05"),
        "force": ("e343k_force",),
    }[mode]
    destination.mkdir(parents=True, exist_ok=True)
    manifest = {}

    def copy(relative, *, required=True):
        src = source / relative
        if not required and not src.is_file():
            return
        dst = destination / relative
        dst.parent.mkdir(parents=True, exist_ok=True)
        if not dst.exists():
            copyfile(src, dst)
        digest = sha(src)
        if digest != sha(dst):
            raise ValueError(f"Receipt differs after copy: {relative}")
        manifest[str(relative)] = digest

    for arm_name in arm_names:
        arm = Path(arm_name)
        if mode == "force" and not (source / arm / "arm.json").is_file():
            continue  # force-only measurement used an external audited checkpoint
        copy(arm / "arm.json")
        construct = arm / ("CXCR4_E343K" if mode == "force" else "CXCR4_reference")
        for item in ("spec.json", "origin.json", "verify-start/receipt.json"):
            copy(construct / item)
        for item in SEGMENT:
            copy(construct / "live/uninterrupted" / item)
        if mode in ("smoke", "force"):
            copy(construct / "live/comparison.json")
    if mode == "ablation":
        copy(Path("ablation.json"))
        copy(Path("ablation.qualia.json"), required=False)
    if mode == "force":
        for file in ("source-audit.json", "frame.json", "frame.npz", "gpu_measure/receipt.json", "gpu_measure/forces-1.f64le",
                     "gpu_measure/forces-2.f64le", "openmm-reference.npy", "openmm-reference.json",
                     "force-comparison.json"):
            copy(Path("e343k_force") / file)
        copy(Path("e343k_force/force-comparison.qualia.json"), required=False)
        copy(Path("e343k_force/openmm-reference-coarse.npy"), required=False)
    with (destination / f"{mode}.sha256.json").open("x") as stream:
        json.dump(dict(mode=mode, native_run_storage="node-local scratch", files_sha256=manifest), stream, indent=2)
        stream.write("\n")
    print(f"Archived {len(manifest)} hash-verified {mode} files in {destination}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("smoke", "ablation", "force"))
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--threads", type=int, default=12)
    args = parser.parse_args()
    archive(args.source, args.destination, args.mode, args.threads)


if __name__ == "__main__":
    main()
