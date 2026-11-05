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
    "8k3z.cif": ("https://files.rcsb.org/download/8K3Z.cif", "1a46db86edcdb1a84b8194198652e769667aaafb78f16de0af4bc7143ffa7169"),
    "P08294.fasta": ("https://rest.uniprot.org/uniprotkb/P08294.fasta", "17ba3c1db7e6521d9bbb03fc8e3b58e2af5e519a0821708133461d2108256610"),
    "P61073.fasta": ("https://rest.uniprot.org/uniprotkb/P61073.fasta", "bf8272d554fb8faa1159ffa93db85dcdb64063cfdc8b8ebf8965a9cd4df6372d"),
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
