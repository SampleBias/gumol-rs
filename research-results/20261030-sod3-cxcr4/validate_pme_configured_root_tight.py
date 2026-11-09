#!/usr/bin/env python3
"""Tighter-accuracy follow-up of the failed repository PME POPC check."""
import json
import os
from pathlib import Path
import re

import numpy as np

import validate_ewald_charge_virial as base
import validate_pme_amber_popc_reference as helpers
import validate_pme_configured_root_popc as previous

GATE = base.GATE
PROTOCOL = GATE/'PME_CONFIGURED_ROOT_TIGHT_PROTOCOL.md'
REPORT = GATE/'pme-configured-root-tight.json'
OUTPUT = base.ROOT/'dev_archive/generated/pme-configured-root-tight-20261108'
ACCURACIES = ('1e-9', '1e-10')


def main():
    if REPORT.exists() or OUTPUT.exists():
        raise FileExistsError('report or raw output directory already exists')
    original = json.loads(previous.REPORT.read_text())
    references = json.loads(previous.PRIOR.read_text())
    if original['status'] != 'failed' or original['failure'] is not None or len(original['cases']) != 3:
        raise ValueError('original failed comparison not available')
    if any(base.sha(Path(p)) != h for p, h in original['input_sha256'].items()):
        raise ValueError('original source, binary or reference input changed')
    pins = {str(p): base.sha(p) for p in [previous.REPORT, previous.PRIOR, PROTOCOL,
            Path(__file__).resolve(), Path(helpers.__file__).resolve(), previous.BINARY]}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    OUTPUT.mkdir(parents=True)
    report = {'schema_version': 1, 'kind': 'repository-amber-pme-order6-tight-accuracy',
              'status': 'incomplete', 'input_sha256': pins, 'original_input_sha256': original['input_sha256'],
              'cases': [], 'failure': None, 'raw_output_directory': str(OUTPUT),
              'limits': original['limits'],
              'limitations': 'Same three related cropped POPC states; no independent conversion or production validation.'}
    try:
        for seed in helpers.SEEDS:
            old = next(c for c in original['cases'] if c['seed'] == seed)
            reference_case = next(c for c in references['cases'] if c['seed'] == seed)
            fixture = helpers.ARCHIVE/f'gumol-ewald-unseen-states-20261108/{seed}'
            refs = helpers.ARCHIVE/f'gumol-ewald-revised-heldout-20261108/{seed}'
            ref_forces = np.loadtxt(refs/'reference-1e-10.txt')
            ref_energy = reference_case['references']['1e-10']['energy']
            last_alpha = old['alpha_per_angstrom']
            for accuracy in ACCURACIES:
                stdout, stderr = OUTPUT/f'{seed}-{accuracy}.stdout', OUTPUT/f'{seed}-{accuracy}.stderr'
                command = [str(previous.BINARY), str(fixture/'popc-smoke.prmtop'),
                           str(fixture/'popc-smoke.inpcrd'), accuracy]
                run = helpers.bounded(command, stdout, stderr, env)
                case = {'seed': seed, 'accuracy': accuracy, 'run': run,
                        'reference_convergence': old['reference_convergence']}
                report['cases'].append(case)
                if run['exit_code'] != 0 or run['timed_out']:
                    raise ValueError(f'diagnostic failed for seed {seed}, accuracy {accuracy}')
                energy, forces = helpers.parse_output(stdout)
                match = re.search(r'alpha_per_angstrom ([0-9.eE+-]+) kmax (\d+)\b', stderr.read_text())
                if match is None:
                    raise ValueError('missing Ewald parameters')
                alpha = float(match.group(1))
                energy_error, energy_limit = abs(energy-ref_energy), .01+1e-5*abs(ref_energy)
                case.update({'alpha_per_angstrom': alpha, 'kmax_diagnostic': int(match.group(2)),
                             'alpha_increased': bool(alpha > last_alpha), 'energy_kj_mol': energy,
                             'reference_energy_kj_mol': ref_energy, 'energy_error_kj_mol': energy_error,
                             'energy_limit_kj_mol': energy_limit, 'energy_passed': bool(energy_error <= energy_limit),
                             'forces': helpers.force_check(forces, ref_forces)})
                case['passed'] = (old['reference_convergence']['passed'] and case['alpha_increased']
                                  and case['energy_passed'] and case['forces']['passed'])
                last_alpha = alpha
        if len(report['cases']) != 6 or any(base.sha(Path(p)) != h for p, h in pins.items()) or any(
                base.sha(Path(p)) != h for p, h in original['input_sha256'].items()):
            raise ValueError('missing cases or changed inputs')
        report['status'] = 'passed' if all(c['passed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
        'cases': [{k: c.get(k) for k in ('seed', 'accuracy', 'passed', 'alpha_per_angstrom',
                   'energy_error_kj_mol', 'forces', 'run')} for c in report['cases']]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
