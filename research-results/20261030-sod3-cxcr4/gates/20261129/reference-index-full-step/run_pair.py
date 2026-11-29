"""Run matched reference CXCR4 workers from the same archived inputs on one host."""
import argparse
import hashlib
import json
import os
import subprocess
import time
from pathlib import Path


CONTROL_PIN = "8cfb2f041c9ac8fe63124ead76f29694956b0d26f7bdaac5d6848e1a24c7562f"
PROTOCOL = {
    "cpu": (1, 4, ("original", "reuse"), 1),
    "strict-gpu": (4, 64, ("original", "reuse", "reuse", "original"), 4),
}


def sha(path):
    with path.open("rb") as f:
        digest = hashlib.sha256()
        for block in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def run(backend, worker, source, output):
    warm, timed, order, threads = PROTOCOL[backend]
    end = warm + timed
    worker = worker.resolve(strict=True)
    source = source.resolve(strict=True)
    require(sha(source / "control.json") == CONTROL_PIN, "archived control differs")
    control = json.loads((source / "control.json").read_bytes())
    for key, filename in (("topology", "system.prmtop"), ("coordinates", "system.inpcrd"),
                          ("selections", "selections")):
        require(sha(source / filename) == control["inputs"][key], filename + " differs")
    require(sha(source / "cell.json") == control["cell_sha256"], "study cell differs")
    control["backend"] = backend
    if backend == "cpu":
        control.pop("target_host")
    control["inputs"]["worker"] = sha(worker)
    control["frame_every"] = end
    output.mkdir()
    for index, mode in enumerate(order):
        block = output / f"{index + 1}-{mode}"
        block.mkdir()
        for filename in ("cell.json", "system.prmtop", "system.inpcrd", "selections"):
            (block / filename).symlink_to(source / filename)
        (block / "control.json").write_text(json.dumps(control, sort_keys=True, separators=(",", ":")))
        env = dict(os.environ, RAYON_NUM_THREADS=str(threads), GUMOL_BENCH_INDEX_MODE=mode,
                   GUMOL_BENCH_WARMUP=str(warm))
        started = time.monotonic()
        with (block / "native.json").open("x") as out, (block / "stderr.log").open("x") as err:
            subprocess.run([worker, "segment", "0", str(end)], cwd=block, env=env, stdout=out,
                           stderr=err, check=True, timeout=900)
        native = json.loads((block / "native.json").read_text())
        timing = native["timing_seconds"]
        require(timing["index_mode"] == mode and timing["warmup_steps"] == warm
                and timing["measured_steps"] == timed, "wrong timed interval")
        print(f"{block.name} complete, {timing['measured_loop_s'] / timed:.4f} s/step; "
              f"worker wall {time.monotonic()-started:.1f} s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backend", choices=PROTOCOL)
    for name in ("worker", "source", "output"):
        parser.add_argument(name, type=Path)
    a = parser.parse_args()
    run(a.backend, a.worker, a.source, a.output)
