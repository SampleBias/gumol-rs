#!/usr/bin/env python3
"""Validate saved finite-strain pressure-reference completeness and identity."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

import phase2

PROTOCOL = phase2.ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/recovery-membrane-pressure-protocol-v1.json'


def finite(value):
    return type(value) in (int, float) and math.isfinite(value)


def validate_reference(data, forces, kind, level, protocol):
    expected_atoms = {'popc': 32512, 'walp': 30976}[kind]
    if (type(data.get('atoms')) is not int or data['atoms'] != expected_atoms
            or type(data.get('molecules')) is not int
            or data['molecules'] <= 0 or data.get('grid') != protocol['reference_grids'][level]
            or not finite(data.get('energy_kj_mol'))):
        raise ValueError(f'{kind} {level}: reference identity differs')
    array = np.asarray(forces)
    if array.shape != (expected_atoms, 3) or not np.isfinite(array).all():
        raise ValueError(f'{kind} {level}: invalid force array')
    axes = data.get('axes')
    if (not isinstance(axes, list) or len(axes) != 3
            or any(not isinstance(a, dict) or type(a.get('axis')) is not int for a in axes)
            or [a['axis'] for a in axes] != [0, 1, 2]):
        raise ValueError(f'{kind} {level}: missing or reordered pressure axis')
    for axis in axes:
        if not finite(axis.get('molecular_kinetic_kj_mol')):
            raise ValueError(f'{kind} {level}: invalid kinetic term')
        rows = axis.get('estimates')
        if not isinstance(rows, list) or len(rows) != 2 or [r.get('strain') for r in rows] != protocol['strains']:
            raise ValueError(f'{kind} {level}: missing or reordered strain')
        for row in rows:
            energies = row.get('energy_kj_mol')
            if (not isinstance(energies, list) or len(energies) != 2 or not all(finite(x) for x in energies)
                    or not finite(row.get('raw_pressure_bar')) or not finite(row.get('pressure_bar'))
                    or not isinstance(row.get('cutoff_crossing_pairs'), list)):
                raise ValueError(f'{kind} {level}: incomplete or nonfinite strain result')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', required=True, type=Path)
    args = parser.parse_args()
    root = args.run.resolve()
    manifest = phase2.load_json((root/'manifest.json').read_text())
    protocol = phase2.load_json(PROTOCOL.read_text())
    if manifest.get('status') != 'membrane_pressure_comparisons_passed_qualification_open':
        raise ValueError('pressure run did not report both numerical passes')
    for kind in ('popc', 'walp'):
        for level in ('coarse', 'fine'):
            stdout, forces = root/kind/level/'stdout', root/kind/level/'forces.npy'
            for path in (stdout, forces):
                if manifest['output_sha256'].get(str(path.relative_to(root))) != phase2.sha(path):
                    raise ValueError(f'pressure output hash differs: {path}')
            validate_reference(phase2.load_json(stdout.read_text()), np.load(forces), kind, level, protocol)
    print(json.dumps({'status': 'reference_shapes_and_hashes_verified', 'systems': ['popc', 'walp'],
                      'limitations': 'Completeness and identities only; not additional physical acceptance.'}))


if __name__ == '__main__':
    main()
