#!/usr/bin/env python3
"""Create or verify a private, content-pinned POPC pilot input bundle."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess


ROOT = Path(__file__).resolve().parents[1]
INPUTS = {
    'topology': ('dev_archive/generated/phase2-build/full-popc-source/popc-pairs-normalized.prmtop',
                 '31a3028eae81a286b733f6b0f95ab387c33afada138e4d5b237d5875625a3328'),
    'coordinates': ('dev_archive/generated/phase2-zenodo-popc-reference-20261111/reconstructed-v1/100000/frame.inpcrd',
                    '23ab2a364afb4b0da8f47f3869426fc847f822efd30c88b65d50bbd355fc8043'),
    'frame': ('dev_archive/generated/phase2-recovery-20261110/fresh-membrane-pressure-v1/popc-pressure-input.json',
              '926e818297d334691374221e6208c867446db72b45af2f71363b4f9ba8ddfff1'),
    'frame_provenance': ('dev_archive/generated/phase2-recovery-20261110/fresh-membrane-pressure-v1/manifest.json',
                         '08b6dc991ad98e64e7e8121e27ce059277580ba4aca78e485c27675cfd367b41'),
    'input_provenance': ('dev_archive/generated/phase2-recovery-20261110/matched-membrane-native-v1/manifest.json',
                         '5bbd566d148e9f93533bea658905d31a786c34d2fc8a269fbe7971d731bf38fd'),
}


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def verify(root, expected, *, check_modes=True):
    root = root.resolve(strict=True)
    manifest_path = root / 'bundle-manifest.json'
    if sha(manifest_path) != expected:
        raise ValueError('bundle manifest digest differs')
    manifest = json.loads(manifest_path.read_text())
    if manifest.get('schema_version') != 1 or not isinstance(manifest.get('files'), dict):
        raise ValueError('unsupported bundle manifest')
    for name, metadata in manifest['files'].items():
        relative = Path(name)
        if relative.is_absolute() or '..' in relative.parts or not relative.parts:
            raise ValueError('invalid bundle path')
        path = root / relative
        if path.is_symlink() or not path.is_file() or not path.resolve().is_relative_to(root):
            raise ValueError(f'invalid bundle file: {name}')
        if (not isinstance(metadata, dict) or set(metadata) != {'sha256', 'mode'}
                or type(metadata['mode']) is not int or not 0 <= metadata['mode'] <= 0o777
                or sha(path) != metadata['sha256']
                or (check_modes and stat.S_IMODE(path.stat().st_mode) != metadata['mode'])):
            raise ValueError(f'bundle content differs: {name}')
    return manifest


def materialize(source, destination, expected):
    source = source.resolve(strict=True)
    destination = destination.resolve()
    if (source == destination or source in destination.parents or destination in source.parents):
        raise ValueError('source and destination must be separate directories')
    manifest = verify(source, expected, check_modes=False)
    destination.mkdir(mode=0o700, parents=True, exist_ok=False)
    for name, metadata in manifest['files'].items():
        src = source / name
        dst = destination / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        with src.open('rb') as inp, dst.open('xb') as out:
            shutil.copyfileobj(inp, out)
        os.chmod(dst, metadata['mode'])
    with (source / 'bundle-manifest.json').open('rb') as inp, (destination / 'bundle-manifest.json').open('xb') as out:
        shutil.copyfileobj(inp, out)
    verify(destination, expected)
    print(json.dumps({'status': 'bundle_materialized', 'files': len(manifest['files'])}))


def create(output):
    output = output.resolve()
    if output == ROOT or output in ROOT.parents:
        raise ValueError('bundle cannot replace the workspace or its parent')
    names = subprocess.check_output(['git', 'ls-files', '-z', '--cached', '--others', '--exclude-standard'], cwd=ROOT)
    files = sorted({name.decode() for name in names.split(b'\0') if name and not name.startswith(b'.vers/')})
    sources = [(ROOT / name, Path('source') / name) for name in files]
    for name, (path, expected) in INPUTS.items():
        source = ROOT / path
        if not source.is_file() or source.is_symlink() or sha(source) != expected:
            raise ValueError(f'historical {name} input or provenance differs')
    frame = json.loads((ROOT / INPUTS['frame'][0]).read_text())
    if frame.get('kind') != 'geometry-frame-not-restart' or frame.get('step') != 1000:
        raise ValueError('saved POPC frame identity differs')
    sources.extend((ROOT / path, Path('inputs') / name) for name, (path, _) in INPUTS.items())
    output.mkdir(mode=0o700, parents=True, exist_ok=False)
    hashes = {}
    for source, relative in sources:
        if source.is_symlink() or not source.is_file():
            raise ValueError(f'not a regular source file: {source}')
        before = sha(source)
        mode = stat.S_IMODE(source.stat().st_mode)
        target = output / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        with source.open('rb') as src, target.open('xb') as dst:
            shutil.copyfileobj(src, dst)
        os.chmod(target, mode)
        if sha(target) != before or sha(source) != before or stat.S_IMODE(source.stat().st_mode) != mode:
            raise ValueError(f'file changed during bundling: {source}')
        hashes[str(relative)] = {'sha256': before, 'mode': mode}
    listed_again = subprocess.check_output(['git', 'ls-files', '-z', '--cached', '--others', '--exclude-standard'], cwd=ROOT)
    if sorted({n.decode() for n in listed_again.split(b'\0') if n and not n.startswith(b'.vers/')}) != files:
        raise ValueError('workspace file set changed during bundling')
    for source, relative in sources:
        item = hashes[str(relative)]
        if (source.is_symlink() or sha(source) != item['sha256']
                or stat.S_IMODE(source.stat().st_mode) != item['mode']):
            raise ValueError(f'file changed before bundling finished: {source}')
    manifest = {
        'schema_version': 1, 'scope': 'private POPC GPU engineering sample',
        'revision': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
        'git_status': subprocess.check_output(['git', 'status', '--short'], cwd=ROOT, text=True),
        'source_file_count': len(files), 'files': hashes,
        'limitations': 'Includes dirty and untracked source but excludes ignored generated data except the pinned POPC inputs and provenance.',
    }
    path = output / 'bundle-manifest.json'
    with path.open('x') as stream:
        json.dump(manifest, stream, indent=2, sort_keys=True)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    expected = sha(path)
    verify(output, expected)
    print(json.dumps({'status': 'bundle_created', 'bundle': str(output),
                      'manifest_sha256': expected, 'source_files': len(files)}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--create', type=Path)
    mode.add_argument('--verify', type=Path)
    mode.add_argument('--materialize', type=Path)
    parser.add_argument('--destination', type=Path)
    parser.add_argument('--expected-sha256')
    args = parser.parse_args()
    if args.create:
        create(args.create)
    elif args.materialize:
        if not args.expected_sha256 or args.destination is None:
            parser.error('--materialize requires --destination and --expected-sha256')
        materialize(args.materialize, args.destination, args.expected_sha256)
    else:
        if not args.expected_sha256:
            parser.error('--verify requires --expected-sha256')
        result = verify(args.verify, args.expected_sha256)
        print(json.dumps({'status': 'bundle_verified', 'files': len(result['files'])}))


if __name__ == '__main__':
    main()
