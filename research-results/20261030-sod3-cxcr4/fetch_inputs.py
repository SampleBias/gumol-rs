#!/usr/bin/env python3
"""Fetch public study inputs, verifying their previously recorded SHA-256."""

import hashlib
import os
import tempfile
import urllib.request
from pathlib import Path

SOURCE = Path(__file__).resolve().parent / "source"
FILES = {
    "2jlp.pdb": ("https://files.rcsb.org/download/2JLP.pdb", "d15a1c5109d4264fbbd644e12d9eb169a851b2b732d8ceb20b2ca86c94cdbd40"),
    "3odu.pdb": ("https://files.rcsb.org/download/3ODU.pdb", "398ddce7a1f7dbe35df064f1b38e70686ba74e30c663bc718fad4cfae24f78f1"),
    "zenodo-popc.gro": ("https://zenodo.org/records/14776136/files/POPC.gro", "5ec34d5a49f208af18b20eaeb97276bd5737e3c8bf6ef265f20fde3718b3e702"),
    "zenodo-popc.top": ("https://zenodo.org/records/14776136/files/POPC.top", "fe563e68ad5a6759b1279c483ec4be77580bfdca570bac07d2322fa6d2a56959"),
}


def main():
    SOURCE.mkdir(exist_ok=True)
    for name, (url, expected) in FILES.items():
        destination = SOURCE / name
        if destination.exists():
            digest = hashlib.sha256(destination.read_bytes()).hexdigest()
            if digest != expected:
                raise ValueError(f"{destination} exists with unexpected SHA-256; leaving it untouched")
            print(f"Verified {destination}")
            continue
        with tempfile.NamedTemporaryFile(dir=SOURCE, delete=False) as temporary:
            temporary_path = Path(temporary.name)
            try:
                with urllib.request.urlopen(url, timeout=120) as response:
                    while chunk := response.read(1024 * 1024):
                        temporary.write(chunk)
                temporary.flush()
                digest = hashlib.sha256(temporary_path.read_bytes()).hexdigest()
                if digest != expected:
                    raise ValueError(f"SHA-256 mismatch for {url}: {digest}")
                os.replace(temporary_path, destination)
            finally:
                temporary_path.unlink(missing_ok=True)
        print(f"Downloaded and verified {destination}")


if __name__ == "__main__":
    main()
