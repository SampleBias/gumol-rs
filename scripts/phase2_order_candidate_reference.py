#!/usr/bin/env python3
"""Independently compare isolated candidate water checkpoints with OpenMM."""
import argparse
import json
from pathlib import Path

import numpy
import openmm
import parmed

import phase2
import phase2_current_build_water_control as control
import phase2_ensemble


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    output = parser.parse_args().output.resolve()
    candidate = control.RECOVERY/'constraint-order-candidate-20261116-v1/manifest.json'
    if phase2.sha(candidate) != '6b2cb2e23652e13edf9975ce214aff4b0950d61065e2937569c83edac2abc2d0':
        raise ValueError('candidate result differs')
    candidate_data = phase2.load_json(candidate.read_text())
    historical = phase2.load_json(control.HISTORICAL.read_text())
    versions = {'openmm': openmm.__version__, 'parmed': parmed.__version__, 'numpy': numpy.__version__}
    if versions != historical['reference_versions']:
        raise ValueError(f'reference environment versions differ: {versions}')
    protocol = control.PROTOCOL.parent/'WATER_ORDER_CANDIDATE_REFERENCE_20261116.md'
    grid = control.PROTOCOL.parent/'ensemble-reference-resource-followup-v4.json'
    xml = Path(openmm.__file__).resolve().parent/'app/data/amber14/tip3p.xml'
    inputs = [candidate, control.HISTORICAL, protocol, grid, Path(__file__).resolve(),
              Path(phase2.__file__).resolve(), Path(phase2_ensemble.__file__).resolve(),
              Path(__file__).with_name('phase2_molecular_npt.py').resolve(), xml,
              control.FIXTURE/'tip3p.pdb', control.FIXTURE/'tip3p.prmtop', control.FIXTURE/'tip3p.inpcrd']
    for path in inputs:
        if str(path) in historical['input_sha256'] and phase2.sha(path) != historical['input_sha256'][str(path)]:
            raise ValueError(f'historical reference input differs: {path}')
    for dt in (1, 2):
        path = candidate.parent/f'{dt}fs-repeat-1/capture.json'
        if phase2.sha(path) != candidate_data['output_sha256'][f'{dt}fs-repeat-1/capture.json']:
            raise ValueError(f'candidate capture differs: {path}')
        inputs.append(path)
    pins = {str(p): phase2.sha(p) for p in inputs}
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed_or_incomplete', 'input_sha256': pins,
              'reference_versions': versions, 'cases': [],
              'scope': 'Fixed-state water force/energy screens; no ensemble or membrane acceptance.'}
    grid_settings = phase2.load_json(grid.read_text())
    for dt in (1, 2):
        case = {'timestep_fs': dt, 'status': 'failed_or_incomplete'}
        try:
            capture = phase2.load_json((candidate.parent/f'{dt}fs-repeat-1/capture.json').read_text())
            frames = capture['checkpoints']
            if [frame['step'] for frame in frames] != [100, 200, 300, 400, 500]:
                raise ValueError('candidate checkpoint schedule differs')
            result = phase2_ensemble.numerical_checks(control.FIXTURE, frames, True, grid_settings)
            case.update(status='passed' if result['passed'] else 'numerical_screen_failed', result=result)
        except Exception as error:
            case['failure'] = f'{type(error).__name__}: {error}'
        report['cases'].append(case)
    if any(not Path(p).is_file() or phase2.sha(Path(p)) != h for p, h in pins.items()):
        report['failure'] = 'pinned input changed during comparison'
    elif all(c['status'] == 'passed' for c in report['cases']):
        report['status'] = 'candidate_water_reference_screens_passed_qualification_open'
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps(report['cases'], allow_nan=False))
    print(report['status'])
    return int(report['status'] != 'candidate_water_reference_screens_passed_qualification_open')


if __name__ == '__main__':
    raise SystemExit(main())
