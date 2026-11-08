#!/usr/bin/env python3
"""Prepare a temporary symmetric closed-cube Ewald investigation."""
import argparse
import difflib
from pathlib import Path
import shutil

import prepare_elongated_ewald_probe as prior

ROOT, GATE, REL = prior.ROOT, prior.GATE, prior.REL


def candidate(source):
    source = prior.candidate(source)
    replacements = [('for ikx in 1..kmax {','for ikx in 1..=kmax {',1),
                    ('for iky in -kmax..kmax {','for iky in -kmax..=kmax {',1),
                    ('for ikz in -kmax..kmax {','for ikz in -kmax..=kmax {',2),
                    ('for iky in 1..kmax {','for iky in 1..=kmax {',1),
                    ('for ikz in 1..kmax {','for ikz in 1..=kmax {',1)]
    for old,new,count in replacements:
        if source.count(old)!=count:
            raise ValueError(f'unexpected reciprocal loop anchor: {old}')
        source=source.replace(old,new)
    return source


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination',type=Path)
    args=parser.parse_args()
    dest=args.destination.resolve()
    if dest.exists():
        raise FileExistsError('destination exists')
    original=(ROOT/REL).read_text()
    modified=candidate(original)
    patch=''.join(difflib.unified_diff(original.splitlines(True),modified.splitlines(True),
                                      fromfile='a/'+str(REL),tofile='b/'+str(REL)))
    path=GATE/'symmetric-ewald-experimental.patch'
    if path.exists() and path.read_text()!=patch:
        raise ValueError('existing patch differs')
    if not path.exists():
        path.write_text(patch)
    dest.mkdir(parents=True)
    for name in ('Cargo.toml','Cargo.lock','README.md','build.rs','rust-toolchain.toml','rustfmt.toml'):
        shutil.copy2(ROOT/name,dest/name)
    for name in ('gumol-core','gumol-sim','gumol-input','gumol-gpu','src','examples','tutorials','benches'):
        shutil.copytree(ROOT/name,dest/name,ignore=shutil.ignore_patterns('target','__pycache__'))
    (dest/REL).write_text(modified)
    print(dest)


if __name__=='__main__':
    main()
