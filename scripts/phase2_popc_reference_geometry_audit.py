#!/usr/bin/env python3
"""Audit atom order and constraint geometry in selected published POPC frames."""
import argparse
import json
from pathlib import Path

import numpy as np
import phase2
from phase2_popc_trajectory_inventory import DATA, SOURCE, EXPECTED, md5

ROOT = phase2.ROOT
HISTORY = ROOT/'dev_archive/generated/phase2-hf-popc-pilot-v2-20261110/output/pilot/constraints.jsonl'
HISTORY_SHA = '694f5fbd2a076d488054ef1666faaa9ec9f749fcf724659196fda2bdd38acde9'
TIMES_PS = (100000, 300000, 500000)


def frame(path):
    lines = path.read_text().splitlines()
    first = lines.index('POSITION')+1
    last = lines.index('END', first)
    fields = [line.split() for line in lines[first:last]]
    if any(len(row) != 7 or int(row[3]) != i+1 for i,row in enumerate(fields)):
        raise ValueError('unexpected G96 atom records')
    coordinates = np.asarray([[float(x) for x in row[-3:]] for row in fields])
    atom_names = [(row[1], row[2]) for row in fields]
    box = np.asarray([float(x) for x in lines[lines.index('BOX')+1].split()])
    return coordinates, atom_names, box


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    result = {'schema_version':1, 'status':'failed',
              'scope':'Three related published POPC trajectory frames; geometry and atom-order audit only.'}
    try:
        if phase2.sha(HISTORY) != HISTORY_SHA or any(md5(p) != h for p,h in EXPECTED.items()):
            raise ValueError('source checksums differ')
        source_lines = (SOURCE/'zenodo-popc.gro').read_text().splitlines()
        if int(source_lines[1]) != 32512:
            raise ValueError('source atom count differs')
        expected_names = [(line[5:10].strip(), line[10:15].strip()) for line in source_lines[2:-1]]
        with HISTORY.open() as stream:
            header = phase2.load_json(next(stream))
        values = np.asarray(header['targets'])
        if values.shape != (25856, 3):
            raise ValueError('constraint target count differs')
        indices = values[:,:2].astype(int)
        targets_nm = values[:,2]/10
        rows = []
        for time_ps in TIMES_PS:
            path = DATA/f'frame-{time_ps}ps.g96'
            positions, names, box = frame(path)
            if positions.shape != (32512,3) or names != expected_names or box.shape != (3,):
                raise ValueError('frame atom ordering or cell differs')
            if not np.isfinite(positions).all() or not np.isfinite(box).all() or np.any(box <= 2):
                raise ValueError('invalid frame geometry')
            distances = positions[indices[:,0]]-positions[indices[:,1]]
            distances -= box*np.rint(distances/box)
            errors = np.abs(np.linalg.norm(distances,axis=1)/targets_nm-1)
            rows.append({'time_ps':time_ps, 'frame_sha256':phase2.sha(path),
                         'atom_order_matches_source':True, 'box_nm':box.tolist(),
                         'maximum_relative_constraint_error':float(np.max(errors)),
                         'median_relative_constraint_error':float(np.median(errors)),
                         'constraints_above_1e-4':int(np.sum(errors > 1e-4))})
        result['frames'] = rows
        result['source_trajectory_sha256'] = phase2.sha(DATA/'POPC.xtc')
        result['source_topology_sha256'] = phase2.sha(SOURCE/'zenodo-popc.top')
        result['source_coordinate_sha256'] = phase2.sha(SOURCE/'zenodo-popc.gro')
        result['native_constraint_history_sha256'] = HISTORY_SHA
        result['analysis_source_sha256'] = phase2.sha(__file__)
        result['interpretation'] = ('Compressed coordinates do not satisfy the native geometry limit as stored; '
                                    'compression and constraint conventions need investigation before force comparison.')
        result['status'] = 'published_frames_geometry_audited'
    except Exception as error:
        result['failure'] = str(error)
    phase2.write_json(output/'manifest.json', result)
    print(json.dumps(result, allow_nan=False))
    return int(result['status'] != 'published_frames_geometry_audited')


if __name__ == '__main__':
    raise SystemExit(main())
