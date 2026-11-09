#!/usr/bin/env python3
"""Repeat two PME observations after an input-validation refactor."""
import json
import os
from pathlib import Path

import numpy as np

import validate_ewald_charge_virial as base
import validate_pme_amber_popc_reference as helpers
import validate_pme_configured_root_popc as first
import validate_pme_configured_root_tight as tight

GATE = base.GATE
PROTOCOL = GATE/'PME_CONFIGURED_ROOT_REFACTOR_PROTOCOL.md'
REPORT = GATE/'pme-configured-root-refactor.json'
OUTPUT = base.ROOT/'dev_archive/generated/pme-configured-root-refactor-20261108'
SEED = 13061


def main():
    if REPORT.exists() or OUTPUT.exists():
        raise FileExistsError('report or raw output directory already exists')
    initial, followup = json.loads(first.REPORT.read_text()), json.loads(tight.REPORT.read_text())
    old = next(c for c in initial['cases'] if c['seed'] == SEED)
    tighter = next(c for c in followup['cases'] if c['seed'] == SEED and c['accuracy'] == '1e-9')
    if initial['status'] != 'failed' or followup['status'] != 'passed' or old['passed'] or not tighter['passed']:
        raise ValueError('earlier outcomes do not match protocol')
    old_paths = [first.OUTPUT/f'{SEED}.stdout', tight.OUTPUT/f'{SEED}-1e-9.stdout']
    if (base.sha(old_paths[0]) != old['run']['stdout_sha256'] or
            base.sha(old_paths[1]) != tighter['run']['stdout_sha256']):
        raise ValueError('prior output hashes do not match')
    fixture = helpers.ARCHIVE/f'gumol-ewald-unseen-states-20261108/{SEED}'
    refs = helpers.ARCHIVE/f'gumol-ewald-revised-heldout-20261108/{SEED}'
    top, crd, ref = fixture/'popc-smoke.prmtop', fixture/'popc-smoke.inpcrd', refs/'reference-1e-10.txt'
    for p in (top, crd, ref):
        if base.sha(p) != initial['input_sha256'][str(p)]:
            raise ValueError('fixture or reference hash differs')
    paths = [first.BINARY, top, crd, ref, first.REPORT, tight.REPORT, PROTOCOL,
             *old_paths, Path(__file__).resolve(), Path(helpers.__file__).resolve(),
             base.ROOT/'examples/phase2_pme_configured_virial.rs',
             base.ROOT/'gumol-input/src/amber.rs', base.ROOT/'gumol-input/src/simulations/system.rs',
             base.ROOT/'gumol-core/src/energy/global/ewald.rs', base.ROOT/'gumol-core/src/energy/global/pme.rs']
    pins = {str(p): base.sha(p) for p in paths}
    reference = np.loadtxt(ref)
    OUTPUT.mkdir(parents=True)
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    report = {'schema_version': 1, 'kind': 'repository-pme-post-refactor-reproduction',
              'status': 'incomplete', 'input_sha256': pins, 'cases': [], 'failure': None,
              'raw_output_directory': str(OUTPUT),
              'limitations': 'One reused state; no independent production validation.'}
    try:
        for accuracy, prior_case, prior_path in (('1e-5', old, old_paths[0]), ('1e-9', tighter, old_paths[1])):
            stdout, stderr = OUTPUT/f'{accuracy}.stdout', OUTPUT/f'{accuracy}.stderr'
            run = helpers.bounded([str(first.BINARY), str(top), str(crd), accuracy], stdout, stderr, env)
            case = {'accuracy': accuracy, 'run': run}
            report['cases'].append(case)
            if run['exit_code'] != 0 or run['timed_out']:
                raise ValueError(f'diagnostic failed at {accuracy}')
            energy, forces = helpers.parse_output(stdout)
            old_energy, old_forces = helpers.parse_output(prior_path)
            energy_difference = energy-old_energy
            force_difference = forces-old_forces
            energy_error = abs(energy-prior_case['reference_energy_kj_mol'])
            energy_limit = .01+1e-5*abs(prior_case['reference_energy_kj_mol'])
            force_check = helpers.force_check(forces, reference)
            reference_pass = energy_error <= energy_limit and force_check['passed']
            case.update({'energy_difference_from_prior_kj_mol': energy_difference,
                         'max_force_difference_from_prior_kj_mol_nm': float(np.max(np.abs(force_difference))),
                         'reference_energy_error_kj_mol': energy_error,
                         'reference_energy_limit_kj_mol': energy_limit, 'reference_forces': force_check,
                         'reference_passed': bool(reference_pass)})
            case['passed'] = (abs(energy_difference) <= 1e-7 and
                              case['max_force_difference_from_prior_kj_mol_nm'] <= 1e-8 and
                              reference_pass == (accuracy == '1e-9'))
        if len(report['cases']) != 2 or any(base.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('missing cases or changed inputs')
        report['status'] = 'passed' if all(c['passed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'], 'cases': report['cases']}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
