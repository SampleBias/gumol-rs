#!/usr/bin/env python3
"""Isolate a research-only sixth-order Amber PME import candidate."""
import difflib
from pathlib import Path
import shutil

import validate_ewald_charge_virial as base

ROOT = base.ROOT
SOURCE = Path('/tmp/gumol-phase2-pme-background-20261108')
DEST = Path('/tmp/gumol-phase2-pme-amber-order6-20261108')
REL = Path('gumol-input/src/amber.rs')
EXAMPLE = Path('examples/phase2_pme_virial.rs')
PATCH = base.GATE/'pme-amber-order6-experimental.patch'


def modified(source):
    old = 'gumol_core::Pme::new(cutoff, options.pme_spacing, 4, Some(ewald.alpha))'
    new = 'gumol_core::Pme::new(cutoff, options.pme_spacing, 6, Some(ewald.alpha))'
    if source.count(old) != 1:
        raise ValueError('Amber PME order anchor changed')
    return source.replace(old, new, 1)


def main():
    if DEST.exists() or PATCH.exists():
        raise FileExistsError('research candidate or patch already exists')
    original = (SOURCE/REL).read_text()
    result = modified(original)
    if base.sha(SOURCE/EXAMPLE) != base.sha(ROOT/EXAMPLE):
        raise ValueError('probe differs from root example')
    shutil.copytree(SOURCE, DEST)
    (DEST/REL).write_text(result)
    PATCH.write_text(''.join(difflib.unified_diff(original.splitlines(True), result.splitlines(True),
                                                 fromfile='a/'+str(REL), tofile='b/'+str(REL))))
    print(DEST)


if __name__ == '__main__':
    main()
