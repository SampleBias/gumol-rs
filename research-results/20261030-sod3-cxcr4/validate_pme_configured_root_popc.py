#!/usr/bin/env python3
"""Compare the repository's configured Amber PME path with retained POPC references."""
import json
import math
import os
from pathlib import Path
import re

import numpy as np

import validate_ewald_charge_virial as base
import validate_pme_amber_popc_reference as helpers

ROOT, GATE = base.ROOT, base.GATE
PROTOCOL = GATE/'PME_CONFIGURED_ROOT_POPC_PROTOCOL.md'
REPORT = GATE/'pme-configured-root-popc.json'
PRIOR = GATE/'ewald-revised-heldout.json'
BINARY = ROOT/'target/release/examples/phase2_pme_configured_virial'
OUTPUT = ROOT/'dev_archive/generated/pme-configured-root-popc-20261108'


def main():
    if REPORT.exists() or OUTPUT.exists():
        raise FileExistsError('report or raw output directory already exists')
    previous = json.loads(PRIOR.read_text())
    if previous['status'] != 'passed':
        raise ValueError('retained reference comparison did not pass')
    inputs = [BINARY, PROTOCOL, PRIOR, Path(__file__).resolve(), Path(helpers.__file__).resolve(),
              ROOT/'examples/phase2_pme_configured_virial.rs', ROOT/'Cargo.toml', ROOT/'Cargo.lock',
              ROOT/'gumol-core/Cargo.toml', ROOT/'gumol-input/Cargo.toml']
    inputs += sorted((ROOT/'gumol-core/src').rglob('*.rs'))
    inputs += sorted((ROOT/'gumol-input/src').rglob('*.rs'))
    inputs += sorted((ROOT/'gumol-sim/src').rglob('*.rs'))
    for seed in helpers.SEEDS:
        fixture = helpers.ARCHIVE/f'gumol-ewald-unseen-states-20261108/{seed}'
        refs = helpers.ARCHIVE/f'gumol-ewald-revised-heldout-20261108/{seed}'
        case = next(c for c in previous['cases'] if c['seed'] == seed)
        for name in ('popc-smoke.prmtop', 'popc-smoke.inpcrd'):
            path = fixture/name
            original = f'/tmp/gumol-ewald-unseen-states-20261108/{seed}/{name}'
            if base.sha(path) != previous['input_sha256'][original]:
                raise ValueError('fixture differs from earlier reference')
            inputs.append(path)
        for tolerance in ('1e-09', '1e-10'):
            path = refs/f'reference-{tolerance}.txt'
            if base.sha(path) != case['references'][tolerance]['forces_sha256']:
                raise ValueError('retained reference force-array hash mismatch')
            inputs.append(path)
    pins = {str(p): base.sha(p) for p in inputs}
    OUTPUT.mkdir(parents=True)
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    report = {'schema_version': 1, 'kind': 'repository-amber-pme-order6-related-popc',
              'status': 'incomplete', 'input_sha256': pins, 'cases': [], 'failure': None,
              'limits': {'wall_seconds': helpers.TIMEOUT, 'address_space_bytes': helpers.LIMIT},
              'raw_output_directory': str(OUTPUT),
              'limitations': 'Related cropped static states and shared Amber inputs; no membrane or production validation.'}
    try:
        for seed in helpers.SEEDS:
            old = next(c for c in previous['cases'] if c['seed'] == seed)
            fixture = helpers.ARCHIVE/f'gumol-ewald-unseen-states-20261108/{seed}'
            refs = helpers.ARCHIVE/f'gumol-ewald-revised-heldout-20261108/{seed}'
            reference = np.loadtxt(refs/'reference-1e-10.txt')
            reference9 = np.loadtxt(refs/'reference-1e-09.txt')
            energy_ref = old['references']['1e-10']['energy']
            energy9 = old['references']['1e-09']['energy']
            ref_force_check = helpers.force_check(reference9, reference)
            ref_energy_limit = .01+1e-5*abs(energy_ref)
            ref_energy_error = abs(energy9-energy_ref)
            ref_pass = (math.isfinite(energy_ref) and math.isfinite(energy9)
                        and ref_energy_error <= ref_energy_limit and ref_force_check['passed'])
            stdout, stderr = OUTPUT/f'{seed}.stdout', OUTPUT/f'{seed}.stderr'
            command = [str(BINARY), str(fixture/'popc-smoke.prmtop'), str(fixture/'popc-smoke.inpcrd'), '1e-5']
            run = helpers.bounded(command, stdout, stderr, env)
            case = {'seed': seed, 'run': run,
                    'reference_convergence': {'energy_error_kj_mol': ref_energy_error,
                                              'energy_limit_kj_mol': ref_energy_limit,
                                              'forces': ref_force_check, 'passed': ref_pass}}
            report['cases'].append(case)
            if run['exit_code'] != 0 or run['timed_out']:
                raise ValueError(f'diagnostic failed for seed {seed}')
            energy, forces = helpers.parse_output(stdout)
            match = re.search(r'alpha_per_angstrom ([0-9.eE+-]+) kmax (\d+)\b', stderr.read_text())
            if match is None:
                raise ValueError('missing Ewald parameters')
            error, limit = abs(energy-energy_ref), .01+1e-5*abs(energy_ref)
            case.update({'alpha_per_angstrom': float(match.group(1)), 'kmax_diagnostic': int(match.group(2)),
                         'energy_kj_mol': energy, 'reference_energy_kj_mol': energy_ref,
                         'energy_error_kj_mol': error, 'energy_limit_kj_mol': limit,
                         'energy_passed': bool(error <= limit),
                         'forces': helpers.force_check(forces, reference)})
            case['passed'] = ref_pass and case['energy_passed'] and case['forces']['passed']
        if len(report['cases']) != 3 or any(base.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('missing cases or changed inputs')
        report['status'] = 'passed' if all(c['passed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
        'cases': [{k: c.get(k) for k in ('seed', 'passed', 'energy_error_kj_mol', 'energy_limit_kj_mol',
                                        'forces', 'alpha_per_angstrom', 'run')} for c in report['cases']]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
