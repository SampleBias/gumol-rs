#!/usr/bin/env python3
"""Inventory the checksum-verified published POPC reference trajectory."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import phase2

ROOT = phase2.ROOT
DATA = ROOT/'dev_archive/generated/phase2-zenodo-popc-reference-20261111'
SOURCE = ROOT/'research-results/20261030-sod3-cxcr4/source'
EXPECTED = {
    DATA/'POPC.xtc': '420b2c3be296184a0b2ce806f947c57a',
    DATA/'POPC.tpr': '716424d4e36167dba060c18d026d65d6',
    SOURCE/'zenodo-popc.top': '6eb7a3cd2f8365573ac8af21d881d82c',
    SOURCE/'zenodo-popc.gro': '1d8cbfc36450b78cf2ff926867c02a66',
}


def md5(path):
    digest = hashlib.md5()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version':1, 'status':'failed',
              'scope':'Exploratory published-trajectory inventory; not independent Gumol dynamics or membrane acceptance.'}
    try:
        if any(md5(path) != expected for path,expected in EXPECTED.items()):
            raise ValueError('downloaded published input checksum differs')
        box_path = DATA/'box.xvg'
        table = np.loadtxt(box_path)
        if (table.shape != (4001, 7) or not np.isfinite(table).all()
                or not np.allclose(table[:,4:], 0) or np.any(table[:,1:4] <= 0)
                or table[0,0] != 100000 or table[-1,0] != 500000
                or not np.allclose(np.diff(table[:,0]), 100)):
            raise ValueError('unexpected trajectory box series')
        # The published source contains 128 POPC molecules, 64 per leaflet.
        # Exclude the last endpoint from 8 equal, non-overlapping 50 ns blocks.
        area = table[:,1]*table[:,2]/64
        blocks = np.asarray([np.mean(x) for x in np.split(area[:-1], 8)])
        report['files'] = {str(p):{'published_md5':EXPECTED[p], 'sha256':phase2.sha(p)} for p in EXPECTED}
        report['box_series_sha256'] = phase2.sha(box_path)
        report['analysis_source_sha256'] = phase2.sha(__file__)
        report['trajectory'] = {'frames':len(table), 'first_time_ps':float(table[0,0]),
                                'last_time_ps':float(table[-1,0]), 'spacing_ps':100,
                                'atoms':32512, 'lipids':128, 'lipids_per_leaflet':64,
                                'coordinate_precision_nm':0.001, 'has_velocities':False}
        report['area_per_lipid_nm2'] = {
            'mean_all_4001_frames':float(np.mean(area)),
            'frame_standard_deviation':float(np.std(area, ddof=1)),
            'first_200_ns_mean':float(np.mean(area[:2000])),
            'last_200_ns_mean':float(np.mean(area[2000:4000])),
            'block_duration_ns':50, 'block_means':blocks.tolist(),
            'standard_error_of_eight_block_means':float(np.std(blocks, ddof=1)/np.sqrt(len(blocks))),
            'limitations':'Exploratory box-area calculation; overlapping trajectory physics, stationarity and block independence are not established.'}
        report['status'] = 'published_trajectory_inventoried'
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps(report, allow_nan=False))
    return int(report['status'] != 'published_trajectory_inventoried')


if __name__ == '__main__':
    raise SystemExit(main())
