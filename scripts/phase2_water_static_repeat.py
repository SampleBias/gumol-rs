#!/usr/bin/env python3
"""Check same-binary reproducibility of a fixed water force evaluation."""
import argparse
import json
import math
import os
from pathlib import Path
import resource
import subprocess

import phase2
import phase2_current_build_water_control as control


def difference(a, b):
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b) and a:
        return max(difference(x, y) for x, y in zip(a, b))
    if (type(a) not in (int, float) or type(b) not in (int, float)
            or not math.isfinite(a) or not math.isfinite(b)):
        raise ValueError('non-finite or mismatched values')
    return abs(a-b)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    output = parser.parse_args().output.resolve()
    prior = control.RECOVERY/'current-build-water-control-20261116-v1/manifest.json'
    if phase2.sha(prior) != 'caa52d53935e2372d5d52ad7fbad2019fab0342c47b4eb03c79ec11f77c63983':
        raise ValueError('original manifest differs')
    original = phase2.load_json(prior.read_text())
    binary_root = control.RECOVERY/'current-build-water-control-binaries-20261116-v1'
    binaries = {name: binary_root/name for name in ('historical', 'current')}
    expected = {'historical': 'e370db3124d3f255aa92d57326b65da36eed93ea3d611e3c5a38ca3e02a5ca3f',
                'current': '1ada5504cf49c6d0ce41d5eeaf722cc5f3b5ccc3aef66b2adaad1925ed569498'}
    for name, path in binaries.items():
        if phase2.sha(path) != expected[name]:
            raise ValueError(f'{name} binary differs')
    for name in ('tip3p.prmtop', 'tip3p.inpcrd'):
        p = control.FIXTURE/name
        if phase2.sha(p) != original['source_pins_sha256'][str(p)]:
            raise ValueError(f'fixture differs: {name}')
    settings = prior.parent/'2fs-baseline/settings.json'
    if phase2.sha(settings) != original['output_sha256']['2fs-baseline/settings.json']:
        raise ValueError('settings differ')
    protocol = control.PROTOCOL.parent/'WATER_STATIC_REPEAT_20261116.md'
    inputs = [prior, protocol, settings, Path(__file__).resolve(), control.FIXTURE/'tip3p.prmtop',
              control.FIXTURE/'tip3p.inpcrd', *binaries.values()]
    pins = {str(p): phase2.sha(p) for p in inputs}
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed_or_incomplete',
              'scope': 'Initial same-state reproducibility only; no physical or ensemble acceptance.',
              'input_sha256': pins, 'cases': []}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')

    def limit():
        resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))

    for name, binary in binaries.items():
        case = {'binary': name, 'status': 'failed_or_incomplete'}
        try:
            captures = []
            for i in (1, 2):
                directory = output/f'{name}-{i}'
                directory.mkdir()
                cmd = [str(binary), str(control.FIXTURE/'tip3p.prmtop'),
                       str(control.FIXTURE/'tip3p.inpcrd'), str(settings), str(directory), '--static']
                with (directory/'stdout.log').open('x') as stdout, (directory/'stderr.log').open('x') as stderr:
                    proc = subprocess.run(cmd, env=env, stdout=stdout, stderr=stderr,
                                          timeout=120, preexec_fn=limit, check=False)
                if proc.returncode:
                    raise ValueError(f'process exited {proc.returncode}')
                capture = phase2.load_json((directory/'capture.json').read_text())
                for key in ('positions_nm', 'forces_kj_mol_nm'):
                    rows = capture[key]
                    if not isinstance(rows, list) or len(rows) != 342 or any(
                            not isinstance(row, list) or len(row) != 3 for row in rows):
                        raise ValueError(f'invalid {key} shape')
                if not isinstance(capture['box_nm'], list) or len(capture['box_nm']) != 3:
                    raise ValueError('invalid box shape')
                captures.append(capture)
            differences = {key: difference(captures[0][key], captures[1][key])
                           for key in ('positions_nm', 'box_nm', 'forces_kj_mol_nm', 'energy_kj_mol')}
            case.update(status='passed' if all(value == 0 for value in differences.values()) else 'different',
                        maximum_absolute_differences=differences)
        except Exception as error:
            case['failure'] = f'{type(error).__name__}: {error}'
        report['cases'].append(case)
    if any(not Path(p).is_file() or phase2.sha(Path(p)) != h for p, h in pins.items()):
        report['failure'] = 'pinned input changed during experiment'
    elif all(case['status'] == 'passed' for case in report['cases']):
        report['status'] = 'static_repeat_passed_qualification_open'
    elif all(case['status'] != 'failed_or_incomplete' for case in report['cases']):
        report['status'] = 'static_repeat_differences_observed'
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p)
                               for p in sorted(output.rglob('*')) if p.is_file()}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps(report['cases'], allow_nan=False))
    print(report['status'])
    return int(report['status'] != 'static_repeat_passed_qualification_open')


if __name__ == '__main__':
    raise SystemExit(main())
