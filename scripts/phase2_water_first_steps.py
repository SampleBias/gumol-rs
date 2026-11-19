#!/usr/bin/env python3
"""Describe first-five-step variability between same-binary water runs."""
import argparse
import json
import os
from pathlib import Path
import resource
import subprocess

import phase2
import phase2_current_build_water_control as control
from phase2_water_static_repeat import difference


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    output = parser.parse_args().output.resolve()
    prior = control.RECOVERY/'current-build-water-control-20261116-v1/manifest.json'
    if phase2.sha(prior) != 'caa52d53935e2372d5d52ad7fbad2019fab0342c47b4eb03c79ec11f77c63983':
        raise ValueError('original control manifest differs')
    original = phase2.load_json(prior.read_text())
    binary_root = control.RECOVERY/'current-build-water-control-binaries-20261116-v1'
    binaries = {name: binary_root/name for name in ('historical', 'current')}
    expected = {'historical': 'e370db3124d3f255aa92d57326b65da36eed93ea3d611e3c5a38ca3e02a5ca3f',
                'current': '1ada5504cf49c6d0ce41d5eeaf722cc5f3b5ccc3aef66b2adaad1925ed569498'}
    for name, path in binaries.items():
        if phase2.sha(path) != expected[name]:
            raise ValueError(f'{name} binary differs')
    settings_path = prior.parent/'2fs-baseline/settings.json'
    if phase2.sha(settings_path) != original['output_sha256']['2fs-baseline/settings.json']:
        raise ValueError('original settings differ')
    for name in ('tip3p.prmtop', 'tip3p.inpcrd'):
        path = control.FIXTURE/name
        if phase2.sha(path) != original['source_pins_sha256'][str(path)]:
            raise ValueError(f'fixture differs: {name}')
    settings = phase2.load_json(settings_path.read_text())
    settings.update(warmup_steps=0, sample_steps=5, sample_interval=1)
    protocol = control.PROTOCOL.parent/'WATER_FIRST_STEPS_20261116.md'
    dependencies = [prior, settings_path, protocol, Path(__file__).resolve(),
                    Path(control.__file__).resolve(), Path(__file__).with_name('phase2_water_static_repeat.py').resolve(),
                    control.FIXTURE/'tip3p.prmtop', control.FIXTURE/'tip3p.inpcrd', *binaries.values()]
    pins = {str(p): phase2.sha(p) for p in dependencies}
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed_or_incomplete', 'input_sha256': pins,
              'scope': 'First five completed steps; descriptive only.', 'cases': []}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')

    def limit():
        resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))

    try:
        for name, binary in binaries.items():
            captures = []
            for i in (1, 2):
                directory = output/f'{name}-{i}'
                directory.mkdir()
                phase2.write_json(directory/'settings.json', settings)
                command = [str(binary), str(control.FIXTURE/'tip3p.prmtop'), str(control.FIXTURE/'tip3p.inpcrd'),
                           str(directory/'settings.json'), str(directory), '--matched-com']
                with (directory/'stdout.log').open('x') as stdout, (directory/'stderr.log').open('x') as stderr:
                    proc = subprocess.run(command, stdout=stdout, stderr=stderr, env=env,
                                          timeout=120, preexec_fn=limit, check=False)
                if proc.returncode:
                    raise ValueError(f'{name} repeat {i} exited {proc.returncode}')
                geometry = phase2.verify_history(directory/'constraints.jsonl', 5)
                capture = phase2.load_json((directory/'capture.json').read_text())
                if (geometry['constraint_count'] != 342 or capture['completed_steps'] != 5
                        or capture['trial_count'] != 0 or capture['degrees_of_freedom'] != 681
                        or capture['momentum_projection'] != 'mass-weighted-after-each-step'
                        or [c['step'] for c in capture['checkpoints']] != [1, 2, 3, 4, 5]):
                    raise ValueError('unexpected trajectory identity')
                for checkpoint in capture['checkpoints']:
                    for key in ('positions_nm', 'forces_kj_mol_nm'):
                        if len(checkpoint[key]) != 342 or any(len(row) != 3 for row in checkpoint[key]):
                            raise ValueError('invalid checkpoint particle shape')
                    if len(checkpoint['box_nm']) != 3:
                        raise ValueError('invalid box shape')
                captures.append(capture)
            rows = []
            for a, b in zip(captures[0]['checkpoints'], captures[1]['checkpoints']):
                rows.append({'step': a['step'], 'maximum_absolute_differences': {
                    k: difference(a[k], b[k]) for k in ('positions_nm', 'forces_kj_mol_nm', 'box_nm', 'energy_kj_mol')}})
            report['cases'].append({'binary': name, 'steps': rows})
        if any(not Path(p).is_file() or phase2.sha(Path(p)) != h for p, h in pins.items()):
            raise ValueError('pinned input changed during experiment')
        report['status'] = 'descriptive_first_steps_completed_qualification_open'
    except Exception as error:
        report['failure'] = f'{type(error).__name__}: {error}'
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p)
                               for p in sorted(output.rglob('*')) if p.is_file()}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps(report['cases'], allow_nan=False))
    print(report['status'], report.get('failure', ''))
    return int(report['status'] != 'descriptive_first_steps_completed_qualification_open')


if __name__ == '__main__':
    raise SystemExit(main())
