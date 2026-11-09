#!/usr/bin/env python3
"""Create an isolated, explicitly diagnostic Ewald background candidate."""
import difflib
from pathlib import Path
import shutil

import validate_ewald_charge_virial as base

DEST = Path('/tmp/gumol-phase2-background-candidate-20261108')
PATCH = base.GATE / 'ewald-background-candidate-experimental.patch'
REL = Path('gumol-core/src/energy/global/ewald.rs')


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f'expected one anchor, found {text.count(old)}: {old!r}')
    return text.replace(old, new, 1)


def candidate(source):
    old = '''    /// k-space contribution to the energy
    fn k_space_energy'''
    new = '''    /// Research-only uniform neutralizing background for charged cells.
    fn background_energy(&self, configuration: &Configuration) -> f64 {
        let q = configuration.particles().charge.iter().sum::<f64>();
        -PI * q * q / (2.0 * self.alpha * self.alpha * configuration.cell.volume() * FOUR_PI_EPSILON_0)
    }

    /// k-space contribution to the energy
    fn k_space_energy'''
    source = replace_once(source, old, new)
    source = replace_once(source, 'return real + self_e + k_space;',
                          'return real + self_e + k_space + ewald.background_energy(configuration);')
    source = replace_once(source, 'return real + k_space;\n    }\n\n    fn molecular_virial',
                          'return real + k_space + ewald.background_energy(configuration) * Matrix3::one();\n    }\n\n    fn molecular_virial')
    source = replace_once(source, 'return real + k_space;\n    }\n}\n\nimpl CoulombicPotential',
                          'return real + k_space + ewald.background_energy(configuration) * Matrix3::one();\n    }\n}\n\nimpl CoulombicPotential')
    source = replace_once(source, 'ewald.self_energy(configuration) + ewald.k_space_energy(configuration)',
                          'ewald.self_energy(configuration) + ewald.k_space_energy(configuration) + ewald.background_energy(configuration)')
    source = replace_once(source, '        ewald.k_space_atomic_virial(configuration)\n    }\n}\n\nimpl GlobalCache',
                          '        ewald.k_space_atomic_virial(configuration) + ewald.background_energy(configuration) * Matrix3::one()\n    }\n}\n\nimpl GlobalCache')
    return source


def main():
    if DEST.exists() or PATCH.exists():
        raise FileExistsError('candidate or patch already exists')
    source = (base.SOURCE/REL).read_text()
    if base.sha(base.SOURCE/REL) != base.sha(base.ARCHIVE/REL):
        raise ValueError('baseline source differs from retained research candidate')
    modified = candidate(source)
    shutil.copytree(base.SOURCE, DEST)
    (DEST/REL).write_text(modified)
    PATCH.write_text(''.join(difflib.unified_diff(source.splitlines(True), modified.splitlines(True),
                                                 fromfile='a/'+str(REL), tofile='b/'+str(REL))))
    print(DEST)


if __name__ == '__main__':
    main()
