#!/usr/bin/env python3
"""Independently reconstruct finite Ewald water energies for both vector sets."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def water_energy(closed):
    xyz = np.array([[0., 0., 0.], [-0.7, -0.7, 0.3], [0.3, -0.3, -0.8]])
    charge = np.array([-0.8476, 0.4238, 0.4238])
    alpha, length, kmax, eps = math.pi/8, 20., 10, 7.197589831304046
    bound = kmax+1 if closed else kmax
    half = []
    for x in range(bound):
        for y in range(-kmax, bound):
            for z in range(-kmax, bound):
                if not (x > 0 or (x == 0 and y > 0) or (x == 0 and y == 0 and z > 0)):
                    continue
                if x*x+y*y+z*z <= 1.0001*kmax*kmax:
                    half.append((x,y,z))
    k = np.asarray(half, dtype=float)*(2*math.pi/length)
    k2 = np.sum(k*k, axis=1)
    rho = np.exp(1j*(k@xyz.T))@charge
    reciprocal = float(np.sum((4*math.pi/length**3)*np.exp(-k2/(4*alpha**2))/k2*np.abs(rho)**2))/eps
    self_term = -alpha/math.sqrt(math.pi)*float(charge@charge)/eps
    exclusion = 0.0
    for i in range(3):
        for j in range(i+1, 3):
            distance = float(np.linalg.norm(xyz[i]-xyz[j]))
            exclusion -= charge[i]*charge[j]*math.erf(alpha*distance)/(eps*distance)
    return {'vectors': len(half), 'reciprocal': reciprocal, 'self': self_term,
            'exclusion': exclusion, 'total': reciprocal+self_term+exclusion}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--test-log', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('use new path')
    text = args.test_log.read_text()
    match = re.search(r'---- energy::global::ewald::tests::molecules::energy stdout ----.*?left\s*=\s*([^\s]+)\s+right\s*=\s*([^\s]+)', text, re.S)
    if not match:
        raise ValueError('expected failing water test not found')
    observed_closed, observed_old = map(float, match.groups())
    paths = [args.test_log, Path(__file__).resolve(), ROOT/'gumol-core/src/energy/global/ewald.rs',
             ROOT/'gumol-core/src/consts.rs', GATE/'EWALD_REGRESSION_AUDIT_PROTOCOL.md']
    pins = {str(p): sha(p) for p in paths}
    old, new = water_energy(False), water_energy(True)
    old_err, new_err = abs(old['total']-observed_old), abs(new['total']-observed_closed)
    report = {'schema_version': 1, 'kind': 'independent-water-ewald-golden-audit',
              'status': 'passed' if max(old_err,new_err) < 1e-12 else 'failed',
              'input_sha256': pins, 'legacy': old, 'closed': new,
              'observed_legacy_total': observed_old, 'observed_closed_total': observed_closed,
              'legacy_abs_difference': old_err, 'closed_abs_difference': new_err,
              'independent_delta': new['total']-old['total'],
              'observed_delta': observed_closed-observed_old,
              'limitations': 'Finite sums only; does not establish convergence or production validity.'}
    if any(sha(Path(p)) != h for p,h in pins.items()):
        raise ValueError('inputs changed')
    with args.output.open('x') as f:
        json.dump(report, f, indent=2, allow_nan=False); f.write('\n')
    print(json.dumps(report, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
