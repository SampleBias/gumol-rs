#!/usr/bin/env python3
"""Inspect a pinned larger variable-cell export without assigning a membrane gate."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from screen_popc_verified import MAX_EXPORT_BYTES, digest, unique_object

PROFILE = {'version': 2, 'algorithm': 'experimental-synchronized-position-impulse-v1',
           'constraint_policy': 'hydrogen-bonds', 'thermostat': 'seeded-csvr',
           'pressure_tau_fs': 1300.0, 'compressibility_per_bar': 0.003,
           'lateral_pressure_bar': 110.0, 'normal_pressure_bar': 90.0,
           'validated_for_production': False, 'scope': 'larger-amber-engineering-smoke',
           'max_atoms': 40000, 'max_steps': 4, 'max_particle_steps': 80000}


def inspect(path, expected_sha256, leaflet_counts=None):
    digest(expected_sha256, 'cell export digest')
    with path.open('rb') as source:
        raw = source.read(MAX_EXPORT_BYTES + 1)
    if len(raw) > MAX_EXPORT_BYTES or hashlib.sha256(raw).hexdigest() != expected_sha256:
        raise ValueError('cell export is oversized or differs from its supplied digest')
    data = json.loads(raw, object_pairs_hook=unique_object)
    if not isinstance(data, dict) or set(data) != {'schema_version','operation','status','detail'} or type(data['schema_version']) is not int or (data['schema_version'],data['operation'],data['status']) != (3,'verified-large-variable-cell-series','ok'):
        raise ValueError('unsupported smoke cell export envelope')
    detail = data['detail']
    keys = {'kind','version','verification','source','time_source','cell_units','cell_mode','frame_count','frames'}
    if not isinstance(detail, dict) or set(detail) != keys or detail['kind'] != 'verified-large-variable-cell-series' or type(detail['version']) is not int or detail['version'] != 3 or detail['verification'] != 'file-integrity-and-component-consistency-only' or detail['time_source'] != 'verified-fixed-step-schedule' or detail['cell_units'] != 'angstrom' or detail['cell_mode'] != 'variable-orthorhombic':
        raise ValueError('unsupported smoke export policy')
    source = detail['source']
    source_keys = {'run_id','attempt_id','record_sha256','record_digest_matched','analysis_record_sha256','analysis_record_digest_matched','capture_sha256','trajectory_sha256','execution_profile','cell_trace_policy'}
    if not isinstance(source, dict) or set(source) != source_keys or source['record_digest_matched'] is not True or source['analysis_record_digest_matched'] is not True or source['cell_trace_policy'] != 'capture-per-frame-binary64-v1':
        raise ValueError('source or analysis record pins are missing')
    for key in ('record_sha256','analysis_record_sha256','capture_sha256','trajectory_sha256'):
        digest(source[key], key)
    for key in ('run_id','attempt_id'):
        if not isinstance(source[key],str) or not source[key] or source[key] != source[key].strip():
            raise ValueError('invalid source identity')
    profile=source['execution_profile']
    if not isinstance(profile,dict) or profile != PROFILE or type(profile.get('version')) is not int or profile.get('validated_for_production') is not False or any(type(profile.get(k)) is not int for k in ('max_atoms','max_steps','max_particle_steps')):
        raise ValueError('unsupported larger smoke profile')
    if leaflet_counts is not None and (not isinstance(leaflet_counts,(tuple,list)) or len(leaflet_counts)!=2 or any(type(n) is not int or n<=0 or n>40000 for n in leaflet_counts)):
        raise ValueError('leaflet counts must be two positive integers')
    frames=detail['frames']
    if not isinstance(frames,list) or type(detail['frame_count']) is not int or detail['frame_count'] != len(frames) or not 1 <= len(frames) <= 4:
        raise ValueError('invalid smoke frame count')
    results=[];previous=0;ratio=None
    for frame in frames:
        if not isinstance(frame,dict) or set(frame) != {'step','time_ps','a_angstrom','b_angstrom'} or type(frame['step']) is not int or not previous < frame['step'] <= 4:
            raise ValueError('invalid smoke frame step')
        time=frame['time_ps']
        if type(time) not in (int,float) or not math.isfinite(time) or time<=0:
            raise ValueError('invalid smoke frame time')
        if ratio is None:ratio=time/frame['step']
        if abs(time-ratio*frame['step'])>1e-8+abs(time)*1e-10:
            raise ValueError('smoke frame time disagrees with schedule')
        a,b=frame['a_angstrom'],frame['b_angstrom']
        if not isinstance(a,list) or not isinstance(b,list) or len(a)!=3 or len(b)!=3 or any(type(x) not in (int,float) or not math.isfinite(x) for x in a+b) or a[0]<=0 or b[1]<=0 or any(abs(x)>1e-10 for x in (a[1],a[2],b[0],b[2])):
            raise ValueError('invalid orthorhombic cell vectors')
        area=a[0]*b[1]
        if not math.isfinite(area):raise ValueError('nonfinite cell area')
        item={'step':frame['step'],'time_ps':time,'cell_area_angstrom2':area}
        if leaflet_counts is not None:item['area_per_supplied_leaflet_lipid_angstrom2']=[area/n for n in leaflet_counts]
        results.append(item);previous=frame['step']
    return {'schema_version':1,'kind':'popc-engineering-smoke-cell-inspection','status':'ok',
            'scientific_gate':'not evaluated','export_sha256':expected_sha256,'source':source,
            'leaflet_counts':list(leaflet_counts) if leaflet_counts is not None else None,
            'leaflet_counts_provenance':'caller supplied; composition and leaflets are not verified',
            'frames':results,'limitations':'Integrity depends on trusted pins; this diagnostic profile does not validate membrane physics, equilibration, production sampling or restart.'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('export',type=Path)
    parser.add_argument('--export-sha256',required=True)
    parser.add_argument('--leaflet-counts',type=int,nargs=2)
    args=parser.parse_args()
    print(json.dumps(inspect(args.export,args.export_sha256,args.leaflet_counts),indent=2,allow_nan=False))


if __name__=='__main__':main()
