"""Verify both conditioned E343K starts and challenge the native reader with swapped coordinates."""
import argparse
import hashlib
import io
import json
import lzma
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4] / "scripts"))
from phase5_membrane_preflight import MEMBRANES, prepared_model
from study_attempt import require, sha

STARTUP_PINS = {
    41001: "d6566a323441f7c9ac4b8ba84f0dd0f8eda924fb8ae475534455c137526ec6ca",
    41002: "ae7aaf95f3e149981e29b63207747a096dd7fbf48b1a6a4b2f3208f8cab8881c",
}


def audit(worker, work):
    worker = worker.resolve(strict=True)
    work.mkdir()
    results = {}
    for start, pin in STARTUP_PINS.items():
        proof = prepared_model("CXCR4_E343K", start)
        label = proof["model"]
        source = MEMBRANES / "conditioned" / label
        record = source / "cpu-startup.json"
        require(sha(record) == proof["receipts_sha256"][record.name] == pin, "unexpected startup record")
        directory = work / str(start)
        directory.mkdir()
        raw = (MEMBRANES / "E343K.tar.xz").read_bytes()
        require(hashlib.sha256(raw).hexdigest() == proof["archive_sha256"], "model archive differs")
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:xz") as archive:
            with archive.extractfile(f"{label}/system.prmtop") as src, (directory / "system.prmtop").open("xb") as dst:
                shutil.copyfileobj(src, dst)
        with lzma.open(source / "conditioned.inpcrd.xz") as src, (directory / "system.inpcrd").open("xb") as dst:
            shutil.copyfileobj(src, dst)
        output = directory / "verified"
        subprocess.run([worker, "verify-start", directory, record, pin, output], check=True)
        receipt = json.loads((output / "receipt.json").read_bytes())
        require(receipt["preparation"] == label and receipt["preparation_sha256"] == pin
                and receipt["topology_sha256"] == proof["inputs_sha256"]["topology"]
                and receipt["coordinate_sha256"] == proof["inputs_sha256"]["coordinates"]
                and receipt["worker_sha256"] == sha(worker), "native input readback differs")
        results[start] = {"phase4": proof, "native_input_check": receipt}
    for start, other in ((41001, 41002), (41002, 41001)):
        directory = work / f"swapped-{start}"
        directory.mkdir()
        (directory / "system.prmtop").symlink_to(work.resolve() / str(start) / "system.prmtop")
        (directory / "system.inpcrd").symlink_to(work.resolve() / str(other) / "system.inpcrd")
        record = MEMBRANES / "conditioned" / results[start]["phase4"]["model"] / "cpu-startup.json"
        output = directory / "unexpected"
        result = subprocess.run([worker, "verify-start", directory, record, STARTUP_PINS[start], output],
                                capture_output=True, text=True)
        require(result.returncode != 0 and "input digest differs for" in result.stderr
                and "system.inpcrd" in result.stderr and not output.exists(), "coordinate swap did not fail closed")
        results[start]["rejected_coordinates_from_preparation"] = other
    return {"scope": "conditioned Amber input identity and native inventory", "preparations": results,
            "endpoint_force_agreement_measured": False,
            "required_for_force_comparison": [
                "Variant-specific frozen checkpoints with verified restart lineage and numerical controls at both study temperatures",
                "Converged double-precision CPU reference force arrays and relative energies for the selected endpoints",
                "Repeated strict-device native force reads and relative energy comparisons on those same frozen coordinates",
            ]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("worker", type=Path)
    parser.add_argument("new_work_directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.worker, args.new_work_directory), indent=2, allow_nan=False))
