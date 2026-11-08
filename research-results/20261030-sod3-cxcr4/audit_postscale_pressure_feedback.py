#!/usr/bin/env python3
"""Decompose the first post-projection pressure change in pinned probe logs."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--experiment', required=True, type=Path)
    parser.add_argument('--work-dir', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('output exists')
    report = json.loads(args.experiment.read_text())
    if len(report['cases']) != 4 or report['failure'] is not None:
        raise ValueError('incomplete original experiment')
    paths = [args.experiment, Path(__file__).resolve(),
             Path(__file__).with_name('gates')/'20261108/phase-02-engine/POSTSCALE_FEEDBACK_FOLLOWUP.md']
    output = {'schema_version': 1, 'kind': 'post-hoc-postscale-pressure-decomposition',
              'status': 'incomplete', 'cases': [], 'input_sha256': {},
              'limitations': 'Diagnostic decomposition of two dimers at one matched cell and one step; not a complete pressure convention or membrane validation.'}
    for index, case in enumerate(report['cases']):
        logs = [args.work_dir/f'command-{6*index+i:03}.log' for i in (1, 2)]
        for path in logs:
            if sha(path) != report['artifact_sha256'][path.name]:
                raise ValueError(f'log differs from experiment pin: {path}')
        paths.extend(logs)
        frames = [json.JSONDecoder().raw_decode(path.read_text())[0] for path in logs]
        if [v['mode'] for v in frames] != ['baseline', 'projected'] or any(v['dt_fs'] != case['dt_fs'] for v in frames):
            raise ValueError('probe identity differs')
        before, after = (v['frames'] for v in frames)
        p0 = np.asarray(after[0]['pressure_bar'])-np.asarray(before[0]['pressure_bar'])
        box_delta = np.asarray(after[1]['box_nm'])-np.asarray(before[1]['box_nm'])
        volume = float(np.prod(before[1]['box_nm']))
        pressure_delta = np.asarray(after[1]['pressure_bar'])-np.asarray(before[1]['pressure_bar'])
        position_delta = np.asarray(after[1]['position_virial_kj_mol'])-np.asarray(before[1]['position_virial_kj_mol'])
        feedback = 2*16.60538783*position_delta/volume
        remainder = pressure_delta-feedback
        initial = float(np.max(np.abs(p0)))
        box_error = float(np.max(np.abs(box_delta)))
        residual = float(np.max(np.abs(remainder)))
        result = {'box': case['box'], 'dt_fs': case['dt_fs'], 'step0_pressure_difference_max_bar': initial,
                  'step1_box_difference_max_nm': box_error, 'step1_volume_nm3': volume,
                  'step1_pressure_difference_bar': pressure_delta.tolist(),
                  'step1_position_impulse_pressure_difference_bar': feedback.tolist(),
                  'step1_other_terms_and_rounding_max_bar': residual,
                  'passed': initial < 1e-9 and box_error < 1e-12 and residual < 1e-4}
        output['cases'].append(result)
    output['input_sha256'] = {str(path): sha(path) for path in paths}
    output['status'] = 'passed' if all(c['passed'] for c in output['cases']) else 'failed'
    with args.output.open('x') as file:
        json.dump(output, file, indent=2, allow_nan=False)
        file.write('\n')
    print(json.dumps({'status': output['status'], 'cases': output['cases']}, indent=2))
    if output['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
