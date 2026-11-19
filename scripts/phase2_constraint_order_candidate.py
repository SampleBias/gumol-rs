#!/usr/bin/env python3
"""Run the prospective isolated constraint-ordering candidate control."""
import argparse
import json
from pathlib import Path

import phase2
import phase2_current_build_water_control as control
from phase2_water_static_repeat import difference


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate-binary', type=Path, required=True)
    parser.add_argument('--candidate-source', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    binary, source, output = args.candidate_binary.resolve(), args.candidate_source.resolve(), args.output.resolve()
    prior = control.RECOVERY/'current-build-water-control-20261116-v1/manifest.json'
    if phase2.sha(prior) != 'caa52d53935e2372d5d52ad7fbad2019fab0342c47b4eb03c79ec11f77c63983':
        raise ValueError('original control manifest differs')
    original = phase2.load_json(prior.read_text())
    protocol = control.PROTOCOL.parent/'WATER_CONSTRAINT_ORDER_CANDIDATE_20261116.md'
    patch = protocol.parent/'water-constraint-order-candidate-20261116.patch'
    if phase2.sha(Path(control.__file__).resolve()) != original['input_sha256'][str(Path(control.__file__).resolve())]:
        raise ValueError('original control runner differs')
    for name in ('tip3p.prmtop', 'tip3p.inpcrd'):
        path = control.FIXTURE/name
        if phase2.sha(path) != original['source_pins_sha256'][str(path)]:
            raise ValueError(f'fixture differs: {name}')
    inputs = [prior, binary, source, protocol, patch, Path(__file__).resolve(),
              Path(control.__file__).resolve(), Path(__file__).with_name('phase2_water_static_repeat.py').resolve(),
              control.FIXTURE/'tip3p.prmtop', control.FIXTURE/'tip3p.inpcrd']
    for dt in (1, 2):
        for suffix in ('settings.json', 'capture.json'):
            path = prior.parent/f'{dt}fs-current'/suffix
            if phase2.sha(path) != original['output_sha256'][f'{dt}fs-current/{suffix}']:
                raise ValueError(f'prior output changed: {path}')
            inputs.append(path)
    pins = {str(p): phase2.sha(p) for p in inputs}
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed_or_incomplete', 'input_sha256': pins,
              'scope': 'Isolated ordering hypothesis; no physical or ensemble acceptance.', 'cases': []}
    for dt in (1, 2):
        case = {'timestep_fs': dt, 'status': 'failed_or_incomplete'}
        try:
            settings = phase2.load_json((prior.parent/f'{dt}fs-current/settings.json').read_text())
            first = control.run_case(binary, output/f'{dt}fs-repeat-1', settings)
            second = control.run_case(binary, output/f'{dt}fs-repeat-2', settings)
            old = phase2.load_json((prior.parent/f'{dt}fs-current/capture.json').read_text())
            if [c['step'] for c in old['checkpoints']] != [100, 200, 300, 400, 500]:
                raise ValueError('prior capture schedule differs')
            case['candidate_vs_current_descriptive'] = [
                {'step': a['step'], 'maximum_absolute_differences': {
                    k: difference(a[k], b[k]) for k in ('positions_nm', 'forces_kj_mol_nm', 'box_nm', 'energy_kj_mol')}}
                for a, b in zip(first[0]['checkpoints'], old['checkpoints'])]
            case['accepted_trials'] = [first[0]['accepted_trials'], second[0]['accepted_trials']]
            case['maximum_relative_constraint_error'] = max(first[2]['maximum_relative_error'], second[2]['maximum_relative_error'])
            control.compare_cases(first, second)
            case['status'] = 'passed'
        except Exception as error:
            case['failure'] = f'{type(error).__name__}: {error}'
        report['cases'].append(case)
    if any(not Path(p).is_file() or phase2.sha(Path(p)) != h for p, h in pins.items()):
        report['failure'] = 'pinned input changed during experiment'
    elif all(c['status'] == 'passed' for c in report['cases']):
        report['status'] = 'candidate_repeats_passed_qualification_open'
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p)
                               for p in sorted(output.rglob('*')) if p.is_file()}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps(report['cases'], allow_nan=False))
    print(report['status'])
    return int(report['status'] != 'candidate_repeats_passed_qualification_open')


if __name__ == '__main__':
    raise SystemExit(main())
