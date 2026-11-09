#!/usr/bin/env python3
"""Prepare separate PME research trees, with and without a background."""
import difflib
from pathlib import Path
import shutil

import prepare_ewald_background_candidate as previous

ROOT = previous.base.ROOT
BASE = Path('/tmp/gumol-phase2-pme-baseline-20261108')
DEST = Path('/tmp/gumol-phase2-pme-background-20261108')
PATCH = previous.base.GATE/'pme-background-candidate-experimental.patch'
EWALD = Path('gumol-core/src/energy/global/ewald.rs')
PME = Path('gumol-core/src/energy/global/pme.rs')
EXAMPLE = Path('examples/phase2_pme_virial.rs')


def main():
    if BASE.exists() or DEST.exists() or PATCH.exists():
        raise FileExistsError('research tree or patch already exists')
    replace = previous.replace_once
    old_e = (previous.DEST/EWALD).read_text()
    new_e = replace(old_e, '    fn background_energy(&self, configuration: &Configuration) -> f64 {',
                    '    pub(crate) fn background_energy(&self, configuration: &Configuration) -> f64 {')
    old_p = (previous.DEST/PME).read_text()
    new_p = replace(old_p, '        real + self_energy + reciprocal\n',
                    '        real + self_energy + reciprocal + pme.ewald.background_energy(configuration)\n')
    new_p = replace(new_p, '        real + reciprocal\n    }\n}\n\nimpl CoulombicPotential',
                    '        real + reciprocal + pme.ewald.background_energy(configuration) * Matrix3::one()\n    }\n}\n\nimpl CoulombicPotential')
    new_p = replace(new_p, '        pme.ewald.self_energy(configuration) + pme.reciprocal_energy(configuration)\n',
                    '        pme.ewald.self_energy(configuration) + pme.reciprocal_energy(configuration) + pme.ewald.background_energy(configuration)\n')
    new_p = replace(new_p, '        pme.reciprocal_atomic_virial(configuration)\n    }\n}\n\nimpl GlobalCache',
                    '        pme.reciprocal_atomic_virial(configuration) + pme.ewald.background_energy(configuration) * Matrix3::one()\n    }\n}\n\nimpl GlobalCache')
    shutil.copytree(previous.base.SOURCE, BASE)
    shutil.copytree(previous.DEST, DEST)
    shutil.copy2(ROOT/EXAMPLE, BASE/EXAMPLE)
    shutil.copy2(ROOT/EXAMPLE, DEST/EXAMPLE)
    (DEST/EWALD).write_text(new_e)
    (DEST/PME).write_text(new_p)
    patch = []
    for path, old, new in ((EWALD, old_e, new_e), (PME, old_p, new_p)):
        patch.extend(difflib.unified_diff(old.splitlines(True), new.splitlines(True),
                                          fromfile='a/'+str(path), tofile='b/'+str(path)))
    PATCH.write_text(''.join(patch))
    print(BASE, DEST)


if __name__ == '__main__':
    main()
