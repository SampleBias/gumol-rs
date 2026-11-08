#!/usr/bin/env python3
"""Post-hoc direct structure-factor audit of Ewald reciprocal vector changes."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from openmm import app, unit

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
FIXTURE = ROOT/'dev_archive/generated/popc-patch-smoke-20261108/fixture'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vector_set(kmax, box):
    """Positive half-space and spherical mask used by the compared runs."""
    scale = 2*math.pi/box
    cutoff2 = 1.0001 * (max(scale)*kmax)**2
    vectors = set()
    for x in range(kmax):
        for y in range(-kmax, kmax):
            for z in range(-kmax, kmax):
                if not (x > 0 or (x == 0 and y > 0) or (x == 0 and y == 0 and z > 0)):
                    continue
                if float(np.dot(scale*[x,y,z], scale*[x,y,z])) <= cutoff2:
                    vectors.add((x, y, z))
    return vectors


def charges(top):
    lines = top.read_text().splitlines()
    i = lines.index('%FLAG CHARGE')
    if lines[i+1] != '%FORMAT(5E16.8)':
        raise ValueError('unexpected Amber charge format')
    values = []
    for line in lines[i+2:]:
        if line.startswith('%FLAG '):
            break
        values.extend(float(line[j:j+16]) / 18.2223 for j in range(0, len(line), 16) if line[j:j+16].strip())
    return np.asarray(values)


def calculate(xyz, charge, box, alpha, added):
    # Internal energy is converted to kJ/mol using the constants in units.rs.
    kj_per_internal = 1 / ((1e-7 / 1.660538782e-27) / 6.02214179e23)
    coulomb = kj_per_internal / 7.197589831304046
    volume = float(np.prod(box))
    reciprocal = 2*math.pi/box
    force = np.zeros_like(xyz)
    energy = 0.0
    rows = np.asarray(sorted(added), dtype=float)
    for start in range(0, len(rows), 16):
        k = rows[start:start+16]*reciprocal
        k2 = np.sum(k*k, axis=1)
        coefficient = (4*math.pi/volume)*coulomb*np.exp(-k2/(4*alpha*alpha))/k2
        phase = k @ xyz.T
        cos, sin = np.cos(phase), np.sin(phase)
        real, imag = cos @ charge, sin @ charge
        energy += float(np.sum(coefficient*(real*real+imag*imag)))
        projections = (2*coefficient)[:,None]*(real[:,None]*sin-imag[:,None]*cos)
        force += (projections.T @ k)*charge[:,None]*10.0
    return energy, force


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--experiment', type=Path, required=True)
    parser.add_argument('--work-dir', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('use a new report path')
    experiment = json.loads(args.experiment.read_text())
    case = next(c for c in experiment['cases'] if c['tolerance'] == 1e-5)
    old, new = case['arms']['baseline'], case['arms']['long-axis-candidate']
    if old['alpha_per_angstrom'] != new['alpha_per_angstrom']:
        raise ValueError('splitting parameters differ')
    paths = [args.experiment, FIXTURE/'popc-smoke.prmtop', FIXTURE/'popc-smoke.inpcrd',
             GATE/'EWALD_RECIPROCAL_DELTA_FOLLOWUP.md', Path(__file__).resolve()]
    snapshots = [args.work_dir/'baseline-1e-05.txt', args.work_dir/'long-axis-candidate-1e-05.txt']
    if sha(snapshots[0]) != old['snapshot_sha256'] or sha(snapshots[1]) != new['snapshot_sha256']:
        raise ValueError('snapshots differ from recorded comparison')
    manifest = json.loads((FIXTURE/'fixture.json').read_text())
    if sha(paths[1]) != manifest['topology_sha256'] or sha(paths[2]) != manifest['coordinates_sha256']:
        raise ValueError('fixture differs')
    inputs = {str(p): sha(p) for p in paths+snapshots}
    restart = app.AmberInpcrdFile(str(paths[2]))
    xyz = np.asarray(restart.positions.value_in_unit(unit.angstrom))
    box_matrix = np.asarray(restart.boxVectors.value_in_unit(unit.angstrom))
    if not np.allclose(box_matrix, np.diag(np.diag(box_matrix)), atol=1e-12):
        raise ValueError('only orthorhombic cells are supported')
    box = np.diag(box_matrix)
    q = charges(paths[1])
    if len(q) != len(xyz) or not np.isfinite(xyz).all() or not np.isfinite(q).all():
        raise ValueError('invalid input arrays')
    previous, candidate = vector_set(old['kmax'], box), vector_set(new['kmax'], box)
    if not previous < candidate:
        raise ValueError('candidate vector set is not a strict superset')
    analytic_energy, analytic_forces = calculate(xyz, q, box, old['alpha_per_angstrom'], candidate-previous)
    values = []
    for path in snapshots:
        with path.open() as file:
            label, energy = file.readline().split()
            if label != 'energy_kj_mol':
                raise ValueError('invalid snapshot header')
            values.append((float(energy), np.loadtxt(file)))
    if any(force.shape != xyz.shape or not np.isfinite(force).all() for _,force in values):
        raise ValueError('invalid snapshot force arrays')
    measured_energy = values[1][0]-values[0][0]
    measured_forces = values[1][1]-values[0][1]
    energy_residual = abs(analytic_energy-measured_energy)
    force_residual = float(np.max(np.abs(analytic_forces-measured_forces)))
    if any(sha(Path(path)) != digest for path,digest in inputs.items()):
        raise ValueError('inputs changed during calculation')
    result = {'schema_version': 1, 'kind': 'post-hoc-reciprocal-vector-delta',
              'status': 'passed' if energy_residual < 1e-4 and force_residual < 1e-4 else 'failed',
              'input_sha256': inputs, 'alpha_per_angstrom': old['alpha_per_angstrom'],
              'baseline_kmax': old['kmax'], 'candidate_kmax': new['kmax'],
              'baseline_vector_count': len(previous), 'added_vector_count': len(candidate-previous),
              'measured_energy_difference_kj_mol': measured_energy,
              'analytic_added_reciprocal_energy_kj_mol': analytic_energy,
              'absolute_energy_residual_kj_mol': energy_residual,
              'max_force_component_residual_kj_mol_nm': force_residual,
              'tolerances': {'energy_kj_mol': 1e-4, 'force_component_kj_mol_nm': 1e-4},
              'scope': 'post-hoc exact vector-set difference, not a convergence or independent force-field validation'}
    with args.output.open('x') as file:
        json.dump(result, file, indent=2, allow_nan=False)
        file.write('\n')
    print(json.dumps({k:v for k,v in result.items() if k != 'input_sha256'}, indent=2))
    if result['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
