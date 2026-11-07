#!/usr/bin/env python3
"""Restore the recorded GROMACS packages into a new temporary prefix.

Only packages whose bytes match the existing environment record are installed.
The package installer itself is separately identified in the output.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import urllib.parse
import urllib.request


HERE = Path(__file__).resolve().parent
RECORD = HERE / "gates/20261105/final-push/gromacs-environment.json"


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def download_verified(package, directory):
    url = package["url"]
    parsed = urllib.parse.urlparse(url)
    name = Path(parsed.path).name
    if parsed.scheme != "https" or parsed.netloc != "conda.anaconda.org" or not name.endswith(".conda"):
        raise ValueError(f"unsupported package URL: {url}")
    destination = directory / name
    with urllib.request.urlopen(url, timeout=120) as response, destination.open("xb") as output:
        while block := response.read(1024 * 1024):
            output.write(block)
    actual = digest(destination)
    if actual != package["sha256"]:
        raise ValueError(f"package hash mismatch for {name}: {actual}")
    return destination


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--micromamba", type=Path, required=True)
    parser.add_argument("--prefix", type=Path, required=True)
    args = parser.parse_args()
    prefix = args.prefix.resolve()
    if not prefix.is_relative_to(Path("/tmp")) or prefix == Path("/tmp"):
        parser.error("prefix must be a new directory under /tmp")
    if prefix.exists():
        parser.error("prefix already exists; choose a new directory")
    micromamba = args.micromamba.resolve(strict=True)
    packages = json.loads(RECORD.read_text())["packages"]
    with tempfile.TemporaryDirectory(prefix="gumol-gromacs-restore-", dir="/tmp") as temporary:
        directory = Path(temporary)
        files = [download_verified(package, directory) for package in packages]
        explicit = directory / "explicit.txt"
        explicit.write_text("@EXPLICIT\n" + "".join(f"{path.as_uri()}\n" for path in files))
        env = dict(os.environ, MAMBA_ROOT_PREFIX=str(directory / "mamba-root"))
        command = [str(micromamba), "create", "--yes", "--offline", "--prefix", str(prefix), "--file", str(explicit)]
        subprocess.run(command, env=env, check=True)
    gmx = prefix / "bin/gmx_d"
    version = subprocess.check_output([str(gmx), "--version"], text=True, stderr=subprocess.STDOUT)
    print(json.dumps({
        "environment_record_sha256": digest(RECORD),
        "micromamba_sha256": digest(micromamba),
        "micromamba_version": subprocess.check_output([str(micromamba), "--version"], text=True).strip(),
        "gromacs_launcher_sha256": digest(gmx),
        "gromacs_version": version,
        "prefix": str(prefix),
        "package_count": len(packages),
    }, indent=2))


if __name__ == "__main__":
    main()
