#!/usr/bin/env python3
"""Bounded, experimental variable-cell capture; not an isolated Amber run."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261107/phase-02-engine'
FIXTURE = GATE / 'sync-multi-crossing.gro'
PROTOCOL = GATE / 'VARIABLE_CELL_RESEARCH_PROTOCOL.md'
PRODUCER = ROOT / 'target/release/examples/phase2_variable_cell_capture'
DECODER = ROOT / 'target/release/examples/phase2_variable_cell_read'
LIMIT = 32 * 1024 * 1024


def unique(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError('duplicate JSON key')
        result[key] = value
    return result


def read(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError(f'missing or non-regular file: {path}')
    with path.open('rb') as handle:
        raw = handle.read(LIMIT + 1)
    if len(raw) > LIMIT:
        raise ValueError('research file exceeds size limit')
    return raw


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def run(args):
    environment = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1')
    completed = subprocess.run([str(x) for x in args], capture_output=True, check=False,
                               env=environment)
    if completed.returncode:
        raise ValueError(f'research executable failed: {completed.stderr.decode(errors="replace")}')
    if len(completed.stdout) > LIMIT:
        raise ValueError('research executable output exceeds size limit')
    return completed.stdout


def close(a, b, tolerance):
    if type(a) not in (float, int) or type(b) not in (float, int) or not math.isfinite(a) or not math.isfinite(b) or abs(a-b) > tolerance:
        raise ValueError('trajectory disagrees with live state')


def compare(trace, decoded):
    if set(trace) != {'schema_version', 'dt_fs', 'frames'} or trace['schema_version'] != 1 or trace['dt_fs'] != 1 or set(decoded) != {'schema_version', 'frames'} or decoded['schema_version'] != 1:
        raise ValueError('unsupported research trajectory format')
    if len(trace['frames']) != 100 or len(decoded['frames']) != 100:
        raise ValueError('trajectory frame count mismatch')
    previous, changed = [3., 3., 3.], False
    for step, (live, frame) in enumerate(zip(trace['frames'], decoded['frames']), 1):
        if live['step'] != step or frame['step'] != step:
            raise ValueError('trajectory step mismatch')
        close(live['time_ps'], step/1000., 1e-12)
        close(frame['time_ps'], step/1000., 1e-8)
        for name, unit, tolerance in [('positions_nm', 10., 1e-5), ('velocities_nm_ps', 10., 1e-4)]:
            decoded_name = 'positions' if name == 'positions_nm' else 'velocities'
            if len(live[name]) != 4 or len(frame[decoded_name]) != 4:
                raise ValueError('trajectory atom count mismatch')
            for src, dst in zip(live[name], frame[decoded_name]):
                if len(src) != 3 or len(dst) != 3:
                    raise ValueError('invalid vector')
                for x, y in zip(src, dst):
                    close(unit*x, y, tolerance)
        cell, box, scale = frame['cell'], live['box_nm'], live['applied_scale']
        if len(cell) != 3 or len(box) != 3 or len(scale) != 3:
            raise ValueError('invalid cell')
        for i in range(3):
            if len(cell[i]) != 3 or len(scale[i]) != 3 or box[i] <= 0 or scale[i][i] <= 0:
                raise ValueError('invalid cell')
            for j in range(3):
                close(cell[i][j], 10. * box[i] if i == j else 0., 1e-5)
                if i != j:
                    close(scale[i][j], 0., 1e-15)
            close(box[i] / previous[i], scale[i][i], 1e-12)
            changed |= abs(box[i] - 3.) > 1e-6
        previous = box
    if not changed:
        raise ValueError('variable-cell fixture did not change cell')
    return {'frames':100,'final_cell_nm':previous,'cell_changed':True}


def static_identities():
    files = {'producer': PRODUCER, 'decoder': DECODER, 'fixture': FIXTURE,
             'protocol': PROTOCOL, 'workflow': Path(__file__),
             'producer_source': ROOT/'examples/phase2_variable_cell_capture.rs',
             'decoder_source': ROOT/'examples/phase2_variable_cell_read.rs',
             'cargo_lock': ROOT/'Cargo.lock', 'cargo_manifest': ROOT/'Cargo.toml',
             'core_manifest': ROOT/'gumol-core/Cargo.toml',
             'simulation_manifest': ROOT/'gumol-sim/Cargo.toml'}
    result = {key:sha(read(path)) for key,path in files.items()}
    for crate in ('gumol-core', 'gumol-sim'):
        tree = hashlib.sha256()
        for path in sorted((ROOT/crate/'src').rglob('*.rs')):
            name = str(path.relative_to(ROOT)).encode()
            raw = read(path)
            tree.update(len(name).to_bytes(8, 'big'))
            tree.update(name)
            tree.update(len(raw).to_bytes(8, 'big'))
            tree.update(raw)
        result[crate+'_source_tree'] = tree.hexdigest()
    return result


def validate_files(directory, record):
    if set(record) != {'schema_version','kind','status','limitations','static_sha256','files','comparison'} or record['schema_version'] != 1 or record['kind'] != 'experimental-variable-cell-research' or record['status'] != 'complete':
        raise ValueError('unsupported research record')
    if record['static_sha256'] != static_identities():
        raise ValueError('research executable or fixture identity changed')
    files = record['files']
    if not isinstance(files, dict) or set(files) != {'trajectory.trr','trace.json'}:
        raise ValueError('invalid research file list')
    snapshots = {name:read(directory/name) for name in files}
    for name, raw in snapshots.items():
        if files[name] != {'size':len(raw),'sha256':sha(raw)}:
            raise ValueError('research file changed')
    trace = json.loads(snapshots['trace.json'], object_pairs_hook=unique)
    decoded = json.loads(run([DECODER, directory/'trajectory.trr']), object_pairs_hook=unique)
    checked = compare(trace, decoded)
    if checked != record['comparison']:
        raise ValueError('research comparison changed')
    for name, raw in snapshots.items():
        if read(directory/name) != raw:
            raise ValueError('research file changed during verification')
    if record['static_sha256'] != static_identities():
        raise ValueError('research executable or fixture changed during verification')
    return checked


def create(directory):
    directory.mkdir()
    identities = static_identities()
    trace = run([PRODUCER, FIXTURE, '1', directory/'trajectory.trr'])
    with (directory/'trace.json').open('xb') as out:
        out.write(trace)
        out.flush()
        os.fsync(out.fileno())
    snapshots = {name:read(directory/name) for name in ('trajectory.trr','trace.json')}
    decoded = json.loads(run([DECODER,directory/'trajectory.trr']), object_pairs_hook=unique)
    comparison = compare(json.loads(trace, object_pairs_hook=unique), decoded)
    record = {'schema_version':1,'kind':'experimental-variable-cell-research','status':'complete',
              'limitations':'research fixture only; no authentication, restart, CSVR, isolated run or membrane validation',
              'static_sha256':identities,
              'files':{name:{'size':len(raw),'sha256':sha(raw)} for name,raw in snapshots.items()},
              'comparison':comparison}
    validate_files(directory, record)
    raw = (json.dumps(record, indent=2, allow_nan=False)+'\n').encode()
    pending = directory/'record.pending'
    with pending.open('xb') as out:
        out.write(raw)
        out.flush()
        os.fsync(out.fileno())
    os.link(pending, directory/'record.json')
    os.unlink(pending)
    descriptor = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)
    return sha(raw)


def verify(directory, pin):
    if len(pin) != 64 or any(c not in '0123456789abcdef' for c in pin):
        raise ValueError('external record SHA-256 is required')
    raw = read(directory/'record.json')
    if sha(raw) != pin:
        raise ValueError('record digest mismatch')
    result = validate_files(directory, json.loads(raw, object_pairs_hook=unique))
    if read(directory/'record.json') != raw:
        raise ValueError('record changed during verification')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest='command', required=True)
    new = subs.add_parser('create')
    new.add_argument('directory', type=Path)
    check = subs.add_parser('verify')
    check.add_argument('directory', type=Path)
    check.add_argument('--record-sha256', required=True)
    args = parser.parse_args()
    if args.command == 'create':
        print(json.dumps({'status':'complete', 'record_sha256':create(args.directory)}))
    else:
        print(json.dumps({'status':'verified', 'comparison':verify(args.directory,args.record_sha256)}))

if __name__ == '__main__':
    main()
