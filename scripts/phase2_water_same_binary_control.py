#!/usr/bin/env python3
"""Run the prospectively specified same-binary 2 fs water repeats."""
import argparse
import json
from pathlib import Path

import phase2
import phase2_current_build_water_control as control


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    prior = control.RECOVERY/'current-build-water-control-20261116-v1/manifest.json'
    if phase2.sha(prior) != 'caa52d53935e2372d5d52ad7fbad2019fab0342c47b4eb03c79ec11f77c63983':
        raise ValueError('original control manifest differs')
    original = phase2.load_json(prior.read_text())
    binaries = control.RECOVERY/'current-build-water-control-binaries-20261116-v1'
    paths = {'historical': binaries/'historical', 'current': binaries/'current'}
    expected = {'historical': 'e370db3124d3f255aa92d57326b65da36eed93ea3d611e3c5a38ca3e02a5ca3f',
                'current': '1ada5504cf49c6d0ce41d5eeaf722cc5f3b5ccc3aef66b2adaad1925ed569498'}
    for name, path in paths.items():
        if phase2.sha(path) != expected[name]:
            raise ValueError(f'{name} executable differs')
    original_runner = Path(control.__file__).resolve()
    if phase2.sha(original_runner) != original['input_sha256'][str(original_runner)]:
        raise ValueError('original control runner differs')
    for name in ('tip3p.prmtop', 'tip3p.inpcrd'):
        p = control.FIXTURE/name
        if phase2.sha(p) != original['source_pins_sha256'][str(p)]:
            raise ValueError(f'fixture differs: {name}')
    settings_path = prior.parent/'2fs-baseline/settings.json'
    if phase2.sha(settings_path) != original['output_sha256']['2fs-baseline/settings.json']:
        raise ValueError('settings differ from original control')
    settings = phase2.load_json(settings_path.read_text())
    protocol = control.PROTOCOL.parent/'WATER_SAME_BINARY_CONTROL_20261116.md'
    inputs = [prior, original_runner, protocol, Path(__file__).resolve(), settings_path,
              control.FIXTURE/'tip3p.prmtop', control.FIXTURE/'tip3p.inpcrd', *paths.values()]
    pins = {str(p): phase2.sha(p) for p in inputs}
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed_or_incomplete',
              'scope': 'Same-binary repeat controls only; no ensemble or Phase 2 acceptance.',
              'input_sha256': pins, 'cases': []}
    for name, binary in paths.items():
        case = {'binary': name, 'status': 'failed_or_incomplete'}
        try:
            first = control.run_case(binary, output/f'{name}-repeat-1', settings)
            second = control.run_case(binary, output/f'{name}-repeat-2', settings)
            control.compare_cases(first, second)
            case.update(status='passed', accepted_trials=first[0]['accepted_trials'],
                        maximum_relative_constraint_error=max(first[2]['maximum_relative_error'],
                                                              second[2]['maximum_relative_error']))
        except Exception as error:
            case['failure'] = f'{type(error).__name__}: {error}'
        report['cases'].append(case)
    if any(not Path(p).is_file() or phase2.sha(Path(p)) != h for p, h in pins.items()):
        report['failure'] = 'pinned input changed during experiment'
    elif all(case['status'] == 'passed' for case in report['cases']):
        report['status'] = 'same_binary_repeats_passed_qualification_open'
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p)
                               for p in sorted(output.rglob('*')) if p.is_file()}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps(report['cases'], allow_nan=False))
    print(report['status'])
    return int(report['status'] != 'same_binary_repeats_passed_qualification_open')


if __name__ == '__main__':
    raise SystemExit(main())
