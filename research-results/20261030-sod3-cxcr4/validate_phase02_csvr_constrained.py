#!/usr/bin/env python3
"""Independent noncentral-chi-square moment checks for constrained CSVR."""
import argparse
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine'


def validate(data):
    if set(data) != {'schema_version', 'dof', 'constraints', 'integration_steps', 'cases'} or (data['schema_version'], data['dof'], data['constraints'], data['integration_steps']) != (1, 10, 2, 100):
        raise ValueError('unexpected constrained fixture metadata')
    cases = data['cases']
    if not isinstance(cases, list) or len(cases) != 12:
        raise ValueError('expected 12 cases')
    wanted = {(tau, e0, seed) for tau in (10., 100.) for e0 in (2.5, 10.) for seed in (17, 42, 1234)}
    seen, results = set(), []
    for case in cases:
        if set(case) != {'tau_steps', 'initial_energy_kbt', 'seed', 'samples', 'mean', 'variance', 'max_tangent_error'}:
            raise ValueError('unexpected case schema')
        key = (case['tau_steps'], case['initial_energy_kbt'], case['seed'])
        if key not in wanted or key in seen or case['samples'] != 100000:
            raise ValueError('unexpected or duplicate case')
        seen.add(key)
        if any(type(case[name]) not in (int, float) or not math.isfinite(case[name]) for name in ('mean', 'variance', 'max_tangent_error')) or case['variance'] < 0 or not 0 <= case['max_tangent_error'] <= 1e-12:
            raise ValueError('non-finite statistics or non-tangent velocity')
        tau, e0, _ = key
        c = math.exp(-1. / tau)
        a = (1. - c) / 2.
        noncentrality = 2. * c * e0 / (1. - c)
        reference_mean = a * (10. + noncentrality)
        reference_variance = 2. * a*a * (10. + 2. * noncentrality)
        fourth_cumulant = 48. * a**4 * (10. + 4. * noncentrality)
        mean_se = math.sqrt(reference_variance / case['samples'])
        variance_se = math.sqrt((fourth_cumulant + 2. * reference_variance**2) / case['samples'])
        mean_z = (case['mean'] - reference_mean) / mean_se
        variance_z = (case['variance'] - reference_variance) / variance_se
        wrong_dof_separation = 2. * a / mean_se
        passed = abs(mean_z) <= 6. and abs(variance_z) <= 6. and (tau != 10. or wrong_dof_separation > 6.)
        results.append({'case':case, 'expected_mean':reference_mean, 'expected_variance':reference_variance,
                        'mean_z':mean_z, 'variance_z':variance_z, 'wrong_dof_separation_in_se':wrong_dof_separation,
                        'passed':passed})
    if seen != wanted:
        raise ValueError('missing cases')
    return {'status':'passed' if all(r['passed'] for r in results) else 'failed', 'cases':results}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('raw', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    raw = args.raw.read_bytes()
    result = validate(json.loads(raw))
    files = [Path(__file__), ROOT/'examples/phase2_csvr_constrained_moments.rs',
             GATE/'CSVR_CONSTRAINED_PROTOCOL.md', ROOT/'target/release/examples/phase2_csvr_constrained_moments',
             ROOT/'Cargo.lock', ROOT/'Cargo.toml', ROOT/'gumol-core/Cargo.toml', ROOT/'gumol-sim/Cargo.toml']
    for crate in ('gumol-core', 'gumol-sim'):
        files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
    sha = lambda b: hashlib.sha256(b).hexdigest()
    evidence = {'schema_version':1, 'status':result['status'], 'raw_sha256':sha(raw),
                'input_sha256':{str(p.relative_to(ROOT)):sha(p.read_bytes()) for p in files}, 'result':result,
                'limitations':'Conditional moments only; no independent trajectory, barostat, membrane or production validation.'}
    args.output.write_text(json.dumps(evidence, indent=2, allow_nan=False)+'\n')
    if result['status'] != 'passed':
        raise SystemExit(1)

if __name__ == '__main__':
    main()
