#!/usr/bin/env python3
"""Create an isolated Ewald longest-axis parameter-selection experiment."""
import argparse
import difflib
from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
REL = Path('gumol-core/src/energy/global/ewald.rs')


def candidate(source):
    old = '        let min_length = lengths.min();\n'
    new = '        let min_length = lengths.max(); // isolated diagnostic: longest axis\n'
    if source.count(old) != 1:
        raise ValueError('Ewald parameter-selection anchor changed')
    return source.replace(old, new, 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination', type=Path)
    args = parser.parse_args()
    dest = args.destination.resolve()
    if dest.exists():
        raise FileExistsError('destination exists')
    source = (ROOT/REL).read_text()
    changed = candidate(source)
    patch = ''.join(difflib.unified_diff(source.splitlines(True), changed.splitlines(True),
                                         fromfile='a/'+str(REL), tofile='b/'+str(REL)))
    patch_path = GATE/'elongated-ewald-long-axis-experimental.patch'
    if patch_path.exists() and patch_path.read_text() != patch:
        raise ValueError('existing diagnostic patch differs')
    if not patch_path.exists():
        patch_path.write_text(patch)
    dest.mkdir(parents=True)
    for name in ('Cargo.toml', 'Cargo.lock', 'README.md', 'build.rs', 'rust-toolchain.toml', 'rustfmt.toml'):
        shutil.copy2(ROOT/name, dest/name)
    for name in ('gumol-core', 'gumol-sim', 'gumol-input', 'gumol-gpu', 'src', 'examples', 'tutorials', 'benches'):
        shutil.copytree(ROOT/name, dest/name, ignore=shutil.ignore_patterns('target', '__pycache__'))
    (dest/REL).write_text(changed)
    print(dest)


if __name__ == '__main__':
    main()
