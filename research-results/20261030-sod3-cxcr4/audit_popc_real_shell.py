#!/usr/bin/env python3
"""Independently sum the screened ordinary-pair shell outside the cutoff."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np
from openmm import app, unit
import openmm as mm

from validate_ewald_axis_permutations import COULOMB

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('fixture', 'split', 'split-dir', 'work-dir', 'output'):
        parser.add_argument('--'+name, required=True, type=Path)
    args = parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new paths')
    split = json.loads(args.split.read_text())
    if split['status'] != 'completed':
        raise ValueError('split diagnostic incomplete')
    top, crd = args.fixture/'popc-smoke.prmtop', args.fixture/'popc-smoke.inpcrd'
    observed_path = args.split_dir/'alpha_at_k48-signed-delta.txt'
    if sha(observed_path) != split['differences']['alpha_at_k48']['signed_delta_sha256']:
        raise ValueError('observed difference mismatch')
    for path in (top, crd):
        if sha(path) != split['input_sha256'][str(path)]:
            raise ValueError('fixture mismatch')
    paths = [top, crd, args.split, observed_path, Path(__file__).resolve(),
             ROOT/'research-results/20261030-sod3-cxcr4/validate_ewald_axis_permutations.py',
             GATE/'EWALD_REAL_SHELL_AUDIT_PROTOCOL.md']
    pins = {str(p): sha(p) for p in paths}
    start = time.monotonic()
    amber = app.AmberPrmtopFile(str(top))
    system = amber.createSystem(nonbondedMethod=app.Ewald, nonbondedCutoff=1*unit.nanometer,
                                constraints=None, rigidWater=False, ewaldErrorTolerance=1e-10)
    nonbonded = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    charge = np.array([nonbonded.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                       for i in range(system.getNumParticles())])
    n = len(charge)
    exceptions = []
    for i in range(nonbonded.getNumExceptions()):
        a, b, *_ = nonbonded.getExceptionParameters(i)
        exceptions.append(min(a,b)*n+max(a,b))
    exceptions = np.array(sorted(exceptions), dtype=np.int64)
    restart = app.AmberInpcrdFile(str(crd))
    xyz = np.asarray(restart.positions.value_in_unit(unit.angstrom), dtype=float)
    vectors = np.asarray(restart.boxVectors.value_in_unit(unit.angstrom), dtype=float)
    if not np.allclose(vectors, np.diag(np.diag(vectors)), atol=1e-12):
        raise ValueError('non-orthorhombic cell')
    box = np.diag(vectors)
    outer = float(min(box)/2)
    if outer <= 10 or xyz.shape != (n,3):
        raise ValueError('invalid shell or positions')
    alphas = (split['cases'][0]['alpha'], split['cases'][2]['alpha'])
    forces = [np.zeros_like(xyz), np.zeros_like(xyz)]
    energies = [0., 0.]
    selected = excluded = 0
    for start_i in range(0, n, 128):
        end_i = min(n, start_i+128)
        delta = xyz[start_i:end_i,None,:]-xyz[None,:,:]
        delta -= box*np.rint(delta/box)
        r2 = np.sum(delta*delta, axis=2)
        i, j = np.where((r2 > 100.) & (r2 < outer*outer) &
                        (np.arange(start_i,end_i)[:,None] < np.arange(n)[None,:]) &
                        (charge[start_i:end_i,None]*charge[None,:] != 0))
        i = i+start_i
        if len(i) == 0:
            continue
        mask = np.isin(i*n+j, exceptions, assume_unique=True, invert=True)
        excluded += int(np.count_nonzero(~mask))
        i,j = i[mask],j[mask]
        selected += len(i)
        d = xyz[i]-xyz[j]
        d -= box*np.rint(d/box)
        radius = np.linalg.norm(d,axis=1)
        product = COULOMB*charge[i]*charge[j]
        for index, alpha in enumerate(alphas):
            ar = alpha*radius
            screened = np.fromiter(map(math.erfc, ar), dtype=float, count=len(ar))
            energies[index] += float(np.sum(product*screened/radius))
            prefactor = product*(screened/radius**3 +
                         2*alpha/math.sqrt(math.pi)*np.exp(-ar*ar)/radius**2)*10
            vector = prefactor[:,None]*d
            np.add.at(forces[index], i, vector)
            np.add.at(forces[index], j, -vector)
    predicted = forces[0]-forces[1]
    observed = np.loadtxt(observed_path)
    if observed.shape != predicted.shape or not np.all(np.isfinite(predicted)):
        raise ValueError('invalid force arrays')
    residual = observed-predicted
    args.work_dir.mkdir(parents=True)
    arrays = {}
    for name, array in (('shell-low-alpha', forces[0]), ('shell-high-alpha', forces[1]),
                        ('predicted-difference', predicted), ('residual', residual)):
        path = args.work_dir/(name+'.txt')
        np.savetxt(path, array, fmt='%.17g')
        arrays[name] = sha(path)
    if any(sha(Path(p)) != h for p,h in pins.items()):
        raise ValueError('inputs changed')
    rms = lambda a: float(np.sqrt(np.mean(a*a)))
    report = {'schema_version': 1, 'kind': 'posthoc-popc-screened-real-shell-audit',
              'input_sha256': pins, 'alpha_per_angstrom': alphas, 'inner_angstrom': 10., 'outer_angstrom': outer,
              'ordinary_pairs': selected, 'exceptions_removed': excluded,
              'shell_energy_kj_mol': energies, 'predicted_max_force_kj_mol_nm': float(np.max(np.abs(predicted))),
              'predicted_rms_force_kj_mol_nm': rms(predicted),
              'observed_max_force_kj_mol_nm': float(np.max(np.abs(observed))),
              'residual_max_force_kj_mol_nm': float(np.max(np.abs(residual))),
              'residual_rms_force_kj_mol_nm': rms(residual), 'output_sha256': arrays,
              'seconds': time.monotonic()-start,
              'limitations': 'Single fixed state and finite minimum-image shell; residual includes finite-k and farther-image effects.'}
    with args.output.open('x') as f:
        json.dump(report,f,indent=2,allow_nan=False); f.write('\n')
    print(json.dumps(report,indent=2))


if __name__ == '__main__':
    main()
