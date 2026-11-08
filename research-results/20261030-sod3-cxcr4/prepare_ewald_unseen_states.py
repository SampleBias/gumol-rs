#!/usr/bin/env python3
"""Create small rigid-residue perturbations of a pinned POPC static state."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil

import numpy as np
import openmm as mm
from openmm import app, unit

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
SEEDS = (13061, 13079, 13093)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_restart(path, xyz, lengths):
    values = xyz.ravel().tolist()
    with path.open('x') as f:
        f.write('static rigid-residue perturbation\n')
        f.write(f'{len(xyz):6d}\n')
        for start in range(0, len(values), 6):
            f.write(''.join(f'{v:12.7f}' for v in values[start:start+6])+'\n')
        f.write(''.join(f'{v:12.7f}' for v in [*lengths, 90, 90, 90])+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixture', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    parser.add_argument('--report', required=True, type=Path)
    args = parser.parse_args()
    if args.output_dir.exists() or args.report.exists():
        raise FileExistsError('use new paths')
    top, crd, manifest = (args.fixture/x for x in ('popc-smoke.prmtop', 'popc-smoke.inpcrd', 'fixture.json'))
    metadata = json.loads(manifest.read_text())
    if sha(top) != metadata['topology_sha256'] or sha(crd) != metadata['coordinates_sha256']:
        raise ValueError('original fixture differs')
    paths = [top, crd, manifest, Path(__file__).resolve(), GATE/'EWALD_UNSEEN_STATE_GENERATION_PROTOCOL.md']
    pins = {str(p): sha(p) for p in paths}
    topology = app.AmberPrmtopFile(str(top))
    initial = app.AmberInpcrdFile(str(crd))
    xyz = np.asarray(initial.positions.value_in_unit(unit.angstrom), dtype=float)
    vectors = np.asarray(initial.boxVectors.value_in_unit(unit.angstrom), dtype=float)
    if not np.allclose(vectors, np.diag(np.diag(vectors)), atol=1e-12):
        raise ValueError('orthorhombic cell required')
    lengths = np.diag(vectors)
    groups = [[atom.index for atom in residue.atoms()] for residue in topology.topology.residues()]
    if sorted(i for group in groups for i in group) != list(range(len(xyz))):
        raise ValueError('residue membership mismatch')
    args.output_dir.mkdir(parents=True)
    cases = []
    for seed in SEEDS:
        directory = args.output_dir/str(seed)
        directory.mkdir()
        shutil.copyfile(top, directory/'popc-smoke.prmtop')
        shifts = np.random.Generator(np.random.PCG64(seed)).uniform(-0.01, 0.01, (len(groups), 3))
        perturbed = xyz.copy()
        for group, shift in zip(groups, shifts):
            perturbed[group] += shift
        write_restart(directory/'popc-smoke.inpcrd', perturbed, lengths)
        parsed = app.AmberInpcrdFile(str(directory/'popc-smoke.inpcrd'))
        restored = np.asarray(parsed.positions.value_in_unit(unit.angstrom), dtype=float)
        max_serialization = float(np.max(np.abs(restored-perturbed)))
        max_rigidity = max(float(np.max(np.abs((restored[group]-restored[group[0]]) -
                                                 (xyz[group]-xyz[group[0]])))) for group in groups)
        max_shift = float(np.max(np.abs(shifts)))
        passed = max_shift <= 0.01 and max_serialization < 5.1e-8 and max_rigidity < 1.1e-7
        cases.append({'seed': seed, 'atoms': len(xyz), 'residues': len(groups),
                      'max_shift_angstrom': max_shift, 'max_serialization_error_angstrom': max_serialization,
                      'max_relative_coordinate_change_angstrom': max_rigidity,
                      'topology_sha256': sha(directory/'popc-smoke.prmtop'),
                      'coordinates_sha256': sha(directory/'popc-smoke.inpcrd'), 'passed': passed})
    if any(sha(Path(p)) != h for p, h in pins.items()):
        raise ValueError('inputs changed')
    report = {'schema_version': 1, 'kind': 'static-popc-unseen-state-generation',
              'status': 'passed' if all(x['passed'] for x in cases) else 'failed',
              'input_sha256': pins, 'numpy_version': np.__version__, 'openmm_version': mm.version.version,
              'cases': cases, 'limitations': 'Related static perturbations, not independent systems or trajectories.'}
    with args.report.open('x') as f:
        json.dump(report, f, indent=2, allow_nan=False); f.write('\n')
    print(json.dumps(report, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
