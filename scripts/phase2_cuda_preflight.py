#!/usr/bin/env python3
"""Check that NVRTC supports the selected GPU architecture before building."""
import argparse
import ctypes
import json
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nvrtc', required=True)
    parser.add_argument('--capability', help='Explicit capability for an offline diagnostic; otherwise query nvidia-smi')
    args = parser.parse_args()
    if args.capability is None:
        rows = subprocess.check_output(['nvidia-smi', '--query-gpu=compute_cap', '--format=csv,noheader'], text=True).splitlines()
        if len(rows) != 1:
            raise ValueError('expected exactly one GPU')
        capability = rows[0].strip()
    else:
        capability = args.capability
    parts = capability.split('.')
    if len(parts) != 2 or not all(p.isdigit() for p in parts):
        raise ValueError('invalid GPU compute capability')
    arch = int(parts[0]) * 10 + int(parts[1])
    library = ctypes.CDLL(args.nvrtc)
    major, minor, count = ctypes.c_int(), ctypes.c_int(), ctypes.c_int()
    if library.nvrtcVersion(ctypes.byref(major), ctypes.byref(minor)) or library.nvrtcGetNumSupportedArchs(ctypes.byref(count)):
        raise ValueError('NVRTC version or architecture query failed')
    if not 0 < count.value < 100:
        raise ValueError('invalid NVRTC architecture count')
    architectures = (ctypes.c_int * count.value)()
    if library.nvrtcGetSupportedArchs(architectures):
        raise ValueError('NVRTC architecture query failed')
    if arch not in architectures:
        raise ValueError(f'NVRTC {major.value}.{minor.value} does not support compute_{arch}')
    print(json.dumps({'nvrtc_version': [major.value, minor.value], 'compute_capability': capability,
                      'architecture': arch, 'status': 'supported'}))


if __name__ == '__main__':
    main()
