#!/usr/bin/env python3
"""Post-hoc pressure convention sensitivity; never an acceptance result."""
import argparse
import json
import math
from pathlib import Path

import phase2


def scaled_convention_difference(difference, reference_volume, volume):
    """Scale the fixed-composition dispersion pressure difference as 1/V²."""
    if not all(math.isfinite(v) for v in (difference, reference_volume, volume)):
        raise ValueError('nonfinite dispersion follow-up')
    if reference_volume <= 0 or volume <= 0:
        raise ValueError('nonpositive volume')
    return difference * (reference_volume / volume)**2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prior', type=Path, required=True)
    parser.add_argument('--audit', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    prior, audit, output = (p.resolve() for p in (args.prior, args.audit, args.output))
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'cases': [],
              'scope': 'Post-hoc sensitivity using existing states and pressure comparisons; not independent confirmation or Phase 2 acceptance.'}
    try:
        pressure = phase2.load_json((prior / 'manifest.json').read_text())
        diagnostic = phase2.load_json((audit / 'manifest.json').read_text())
        if (pressure['status'] != 'unresolved_pressure_or_numerical_screens' or
                diagnostic['status'] != 'dispersion_convention_explains_bounded_offsets'):
            raise ValueError('original pressure attempt or diagnostic status differs')
        files = [Path(__file__).resolve(), prior / 'manifest.json', audit / 'manifest.json']
        for case in pressure['cases']:
            files.append(prior / (case['kind'] + '-' + case['state']) / 'capture.json')
        report['input_sha256'] = phase2.snapshot_sources(files, output)
        for kind in ('popc', 'walp'):
            audit_case = next(x for x in diagnostic['cases'] if x['kind'] == kind)
            if not audit_case['diagnostic_passed']:
                raise ValueError('dispersion diagnostic did not pass')
            baseline = phase2.load_json((prior / f'{kind}-minimized' / 'capture.json').read_text())
            baseline_volume = math.prod(baseline['box_nm'])
            for state in ('minimized', 'heated'):
                original = next(x for x in pressure['cases'] if x['kind'] == kind and x['state'] == state)
                capture = phase2.load_json((prior / f'{kind}-{state}' / 'capture.json').read_text())
                if capture['atoms'] != baseline['atoms']:
                    raise ValueError('atom count differs within model')
                volume = math.prod(capture['box_nm'])
                axes = []
                for axis in original['axes']:
                    i = axis['axis']
                    correction = scaled_convention_difference(
                        audit_case['predicted_convention_difference_bar'][i], baseline_volume, volume)
                    native_minus_reference = axis['native_bar'] - axis['reference_bar']
                    residual = native_minus_reference - correction
                    axes.append({'axis': i, 'original_difference_bar': native_minus_reference,
                                 'convention_difference_bar': correction, 'residual_bar': residual,
                                 'original_limit_bar': axis['limit_bar'],
                                 'within_original_limit': abs(residual) <= axis['limit_bar']})
                report['cases'].append({'kind':kind, 'state':state, 'volume_nm3':volume, 'axes':axes})
        report['all_residuals_within_original_limits'] = all(
            axis['within_original_limit'] for case in report['cases'] for axis in case['axes'])
        report['status'] = 'post_hoc_sensitivity_calculated'
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(json.dumps(report, allow_nan=False))
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
