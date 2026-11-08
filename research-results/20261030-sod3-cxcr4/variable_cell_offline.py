#!/usr/bin/env python3
"""Isolated versioned box-area analysis of a verified synthetic variable-cell run."""
import argparse
import json
import math
import os
from pathlib import Path

import variable_cell_research as source

FILES = ('record.json', 'trajectory.trr', 'trace.json')
LIMIT = source.LIMIT
PROTOCOL = source.GATE/'VARIABLE_CELL_OFFLINE_V1_PROTOCOL.md'


def dump(value):
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False)+'\n').encode()


def write_new(path, raw):
    with path.open('xb') as out:
        out.write(raw)
        out.flush()
        os.fsync(out.fileno())


def sync_directory(path):
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def analyze(snapshot, source_pin):
    source.verify(snapshot, source_pin)
    decoded = json.loads(source.run([source.DECODER, snapshot/'trajectory.trr']), object_pairs_hook=source.unique)
    frames=[]
    for frame in decoded['frames']:
        cell=frame['cell']
        a,b=cell[0],cell[1]
        area=math.hypot(a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
        if not math.isfinite(area) or area <= 0:
            raise ValueError('invalid frame area')
        frames.append({'step':frame['step'], 'time_ps':frame['time_ps'], 'a_angstrom':a,
                       'b_angstrom':b, 'area_angstrom2':area})
    source.verify(snapshot, source_pin)
    return {'schema_version':1, 'kind':'experimental-variable-cell-box-area',
            'units':'angstrom2', 'frames':frames}


def identities(directory):
    return {name:{'size':len(raw),'sha256':source.sha(raw)}
            for name in FILES for raw in [source.read(directory/name)]}


def create(source_directory, source_pin, output):
    original=source_directory.resolve(strict=True)
    target=output.parent.resolve(strict=True)/output.name
    if original == target or original in target.parents or target in original.parents:
        raise ValueError('source and analysis directories must be separate')
    source.verify(original,source_pin)
    output.mkdir()
    snapshot=output/'source'
    snapshot.mkdir()
    before=identities(original)
    for name in FILES:
        raw=source.read(original/name)
        if before[name] != {'size':len(raw),'sha256':source.sha(raw)}:
            raise ValueError('source changed while snapshotting')
        write_new(snapshot/name,raw)
    sync_directory(snapshot)
    source.verify(original,source_pin)
    source.verify(snapshot,source_pin)
    if identities(original)!=before or identities(snapshot)!=before:
        raise ValueError('source changed during snapshotting')
    result=analyze(snapshot,source_pin)
    raw=dump(result)
    write_new(output/'area.json',raw)
    record={'schema_version':1, 'kind':'experimental-variable-cell-offline-analysis', 'state':'completed',
            'mode':'per-frame-in-plane-cell-area-v1', 'source_record_sha256':source_pin,
            'source_files':before, 'result':{'path':'area.json','size':len(raw),'sha256':source.sha(raw)},
            'frame_count':len(result['frames']), 'workflow_sha256':source.sha(source.read(Path(__file__))),
            'protocol_sha256':source.sha(source.read(PROTOCOL)),
            'limitations':'synthetic box geometry only; no authentication, topology, lipid observable or production validation'}
    if source.read(output/'area.json') != raw or identities(snapshot)!=before:
        raise ValueError('analysis changed before publication')
    source.verify(original,source_pin)
    source.verify(snapshot,source_pin)
    if record['workflow_sha256']!=source.sha(source.read(Path(__file__))) or record['protocol_sha256']!=source.sha(source.read(PROTOCOL)):
        raise ValueError('analysis workflow or protocol changed before publication')
    encoded=dump(record)
    pending=output/'record.pending'
    write_new(pending,encoded)
    os.link(pending,output/'record.json')
    os.unlink(pending)
    sync_directory(output)
    return source.sha(encoded)


def verify(output, source_pin, analysis_pin):
    if len(source_pin)!=64 or len(analysis_pin)!=64 or any(c not in '0123456789abcdef' for c in source_pin+analysis_pin):
        raise ValueError('external source and analysis SHA-256 digests are required')
    raw=source.read(output/'record.json')
    if source.sha(raw)!=analysis_pin:
        raise ValueError('analysis record digest mismatch')
    record=json.loads(raw,object_pairs_hook=source.unique)
    keys={'schema_version','kind','state','mode','source_record_sha256','source_files','result','frame_count','workflow_sha256','protocol_sha256','limitations'}
    if not isinstance(record,dict) or set(record)!=keys or record['schema_version']!=1 or record['kind']!='experimental-variable-cell-offline-analysis' or record['state']!='completed' or record['mode']!='per-frame-in-plane-cell-area-v1' or record['source_record_sha256']!=source_pin:
        raise ValueError('unsupported analysis record or source pin mismatch')
    if record['workflow_sha256']!=source.sha(source.read(Path(__file__))):
        raise ValueError('analysis workflow changed')
    if record['protocol_sha256']!=source.sha(source.read(PROTOCOL)):
        raise ValueError('analysis protocol changed')
    snapshot=output/'source'
    if identities(snapshot)!=record['source_files']:
        raise ValueError('source snapshots changed')
    result_bytes=source.read(output/'area.json')
    if record['result']!={'path':'area.json','size':len(result_bytes),'sha256':source.sha(result_bytes)}:
        raise ValueError('analysis result changed')
    expected=analyze(snapshot,source_pin)
    if dump(expected)!=result_bytes or len(expected['frames'])!=record['frame_count']:
        raise ValueError('analysis result does not match trajectory')
    if (identities(snapshot)!=record['source_files'] or source.read(output/'area.json')!=result_bytes
            or source.read(output/'record.json')!=raw
            or source.sha(source.read(Path(__file__)))!=record['workflow_sha256']
            or source.sha(source.read(PROTOCOL))!=record['protocol_sha256']):
        raise ValueError('analysis files changed during verification')
    return {'frame_count':len(expected['frames']), 'first_area_angstrom2':expected['frames'][0]['area_angstrom2'],
            'last_area_angstrom2':expected['frames'][-1]['area_angstrom2']}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='command',required=True)
    new=sub.add_parser('create')
    new.add_argument('--source',type=Path,required=True)
    new.add_argument('--source-record-sha256',required=True)
    new.add_argument('--output',type=Path,required=True)
    check=sub.add_parser('verify')
    check.add_argument('--analysis',type=Path,required=True)
    check.add_argument('--source-record-sha256',required=True)
    check.add_argument('--analysis-record-sha256',required=True)
    args=p.parse_args()
    if args.command=='create':
        print(json.dumps({'status':'completed','analysis_record_sha256':create(args.source,args.source_record_sha256,args.output)}))
    else:
        print(json.dumps({'status':'verified','detail':verify(args.analysis,args.source_record_sha256,args.analysis_record_sha256)}))

if __name__=='__main__':
    main()
