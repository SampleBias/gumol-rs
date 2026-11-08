#!/usr/bin/env python3
"""Record synthetic checks of the offline POPC numeric screen."""
import hashlib
import json
from pathlib import Path
import platform
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GATE = HERE / "gates/20261107/phase-02-engine"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    inputs = [Path(__file__).resolve(), HERE / "screen_popc_area.py", HERE / "test_screen_popc_area.py",
              GATE / "POPC_AREA_SCREEN_PROTOCOL.md", ROOT / "docs/study-readiness/phase-01-criteria-proposal-v0.3.md",
              ROOT / "docs/study-readiness/phase-01-approval-v0.3.md"]
    pins = {str(p.relative_to(ROOT)): sha(p) for p in inputs}
    command = [sys.executable, "-m", "unittest", "-v", "test_screen_popc_area.py"]
    run = subprocess.run(command, cwd=HERE, text=True, capture_output=True, timeout=120, errors="replace")
    output = run.stdout + "\n" + run.stderr
    if run.returncode or not re.search(r"Ran 5 tests in .*\n\nOK", output):
        raise RuntimeError(f"numeric screen tests failed:\n{output[-5000:]}")
    if any(sha(ROOT / name) != digest for name, digest in pins.items()):
        raise ValueError("source changed during validation")
    print(json.dumps({"schema_version": 1, "status": "passed", "scope": "synthetic numeric screen tests only",
                      "command": command, "tests_passed": 5, "python_version": platform.python_version(),
                      "input_sha256": pins, "limitations": "No POPC trajectory or membrane behavior validated; study gate not evaluated."},
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
