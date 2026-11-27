"""Run the eight frozen E343D reference trials from a checksum-pinned bundle."""
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import tempfile
import time


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(root, expected_digest):
    results = root / "results"
    results.mkdir()
    status = {"input_sha256": expected_digest, "complete": False}
    started = time.monotonic()
    try:
        bundle = root / "input.tar.gz"
        if digest(bundle) != expected_digest:
            raise ValueError("input archive digest mismatch")
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            subprocess.run(["tar", "-xzf", bundle, "-C", work], check=True)
            subprocess.run(["sha256sum", "--strict", "--check", "--quiet", "inputs.sha256"],
                           cwd=work, check=True)
            checker, = work.glob("research-results/*/gates/*/phase-07-qualification/check_cxcr4_trials.py")
            env = dict(os.environ, PYTHONPATH=str(work / "site"), PYTHONNOUSERSITE="1",
                       OPENMM_PLUGIN_DIR=str(work / "site/OpenMM.libs/lib/plugins"),
                       OPENBLAS_NUM_THREADS="1", OPENMM_CPU_THREADS="2", OMP_NUM_THREADS="2")
            version = subprocess.check_output(
                [sys.executable, "-B", "-c",
                 "import openmm, numpy; print(openmm.version.version, numpy.__version__)"],
                env=env, text=True).strip()
            status.update(openmm_numpy=version, python=sys.version, grid=[864, 900, 1152])
            print("Verified inputs. OpenMM and NumPy", version, flush=True)
            case = work / "case"
            extra = case / "extra"
            command = ["timeout", "--kill-after=30s", "5400", sys.executable, "-B", checker,
                       case, "extra", "--construct", "CXCR4_E343D-41001"]
            with subprocess.Popen(command, cwd=work, env=env) as child:
                observed = 0
                while child.poll() is None:
                    try:
                        child.wait(timeout=30)
                    except subprocess.TimeoutExpired:
                        pass
                    count = len(list(extra.glob("force-*.npz")))
                    if count != observed:
                        print("Force arrays observed", count, "of 8", flush=True)
                        observed = count
            status.update(returncode=child.returncode, force_files_observed=observed)
            if extra.is_dir():
                # A failed or timed-out calculation may still have diagnostic files.
                archive = work / "extra.tar.gz"
                subprocess.run(["tar", "-czf", archive, "-C", case, "extra"], check=True)
                shutil.copyfile(archive, results / archive.name)
                checksum = digest(archive)
                if digest(results / archive.name) != checksum:
                    raise ValueError("returned archive digest mismatch")
                print("extra.tar.gz sha256", checksum, flush=True)
                status["archive_sha256"] = checksum
            if child.returncode:
                raise subprocess.CalledProcessError(child.returncode, command)
            measured = json.loads((extra / "result.json").read_bytes())
            if (measured["grid"] != status["grid"] or measured["platform"] != "Reference"
                    or [r["step"] for r in measured["checks"]] != list(range(1, 9))
                    or not all((extra / f"force-{n}.npz").is_file() for n in range(1, 9))):
                raise ValueError("incomplete reference result")
            status["complete"] = True
    finally:
        status.update(wall_seconds=time.monotonic() - started,
                      max_child_rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
        (results / "worker.json").write_text(json.dumps(status, indent=2) + "\n")
        print("worker.json sha256", digest(results / "worker.json"), flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2])
