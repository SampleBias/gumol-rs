#!/usr/bin/env python3
"""Describe atomwise trajectory separation without changing pilot criteria."""
import argparse
import json
from pathlib import Path

import numpy as np
import phase2
from phase2_compare_popc_short_dynamics import DATA
from phase2_popc_continuation import series

ROOT = phase2.ROOT
PROTOCOL = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/published-popc-pilot-divergence-diagnostic-v1.json'
CASE = DATA/'same-state-pilot-1000step-acquisition-v1'


def summary(values):
    if values.ndim != 1 or not len(values) or not np.isfinite(values).all():
        raise ValueError('invalid atomwise differences')
    return {'count': len(values), 'rms': float(np.sqrt(np.mean(values**2))),
            'median': float(np.median(values)), 'p95': float(np.quantile(values, .95)),
            'p99': float(np.quantile(values, .99)), 'maximum': float(np.max(values))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    manifest = CASE/'manifest.json'
    if phase2.sha(manifest) != protocol['acquisition_manifest_sha256']:
        raise ValueError('pilot manifest differs')
    data = phase2.load_json(manifest.read_text())
    if data['status'] != 'continuation_screens_unresolved':
        raise ValueError('unexpected trajectory outcome')
    positions = CASE/'gromacs/positions.xvg'
    velocities = CASE/'gromacs/velocities.xvg'
    states = [CASE/f'native/state-{step}.json' for step in protocol['steps']]
    for path in (positions, velocities, *states):
        if phase2.sha(path) != data['output_sha256'][str(path.relative_to(CASE))]:
            raise ValueError(f'pilot output differs: {path}')
    source = DATA/'frame-100000ps.g96'
    if phase2.sha(source) != data['input_sha256'][str(source)]:
        raise ValueError('source atom identities differ')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope']}
    try:
        pins = phase2.snapshot_sources([Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                ROOT/'scripts/phase2_popc_continuation.py', PROTOCOL, manifest, source, *states], output)
        # The 100-frame series remain in the acquisition directory and are hash checked, not duplicated.
        report['input_sha256'] = {**pins, str(positions): phase2.sha(positions),
                                  str(velocities): phase2.sha(velocities)}
        lines = source.read_text().splitlines()
        start = lines.index('POSITION')+1
        end = lines.index('END', start)
        names = np.asarray([line.split()[1] for line in lines[start:end]])
        if names.shape != (32512,) or set(names) != {'PA', 'PC', 'OL', 'WAT'}:
            raise ValueError('unexpected atom identities')
        qg = series(positions, 1000, 10)
        vg = series(velocities, 1000, 10)
        rows = []
        for step, path in zip(protocol['steps'], states):
            state = phase2.load_json(path.read_text())
            q = np.asarray(state['positions_nm'])
            v = np.asarray(state['velocities_nm_ps'])
            box = np.asarray(state['box_nm'])
            delta = q-qg[step//10]
            delta -= box*np.rint(delta/box)
            pos = np.linalg.norm(delta, axis=1)
            vel = np.linalg.norm(v-vg[step//10], axis=1)
            groups = {'all': np.ones(len(names), dtype=bool),
                      **{name: names == name for name in ('PA', 'PC', 'OL', 'WAT')}}
            row = {'step': step, 'groups': {name: {'position_nm': summary(pos[mask]),
                                                    'velocity_nm_ps': summary(vel[mask])}
                                           for name, mask in groups.items()}}
            rows.append(row)
        report['checkpoints'] = rows
        if any(phase2.sha(path) != digest for path, digest in report['input_sha256'].items()):
            raise ValueError('diagnostic input changed')
        report['status'] = 'trajectory_separation_described'
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure'),
                      'checkpoints': report.get('checkpoints')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
