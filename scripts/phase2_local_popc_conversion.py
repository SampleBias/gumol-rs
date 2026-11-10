#!/usr/bin/env python3
"""Reconstruct and fingerprint the full POPC Amber input locally."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import time

import phase2

ROOT = phase2.ROOT
RESEARCH = ROOT / 'research-results/20261030-sod3-cxcr4'
GATE = RESEARCH / 'gates/20261109/phase-02-build'
PROTOCOL = GATE / 'local-popc-conversion-protocol-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    topology, coordinates = RESEARCH / 'source/zenodo-popc.top', RESEARCH / 'source/zenodo-popc.gro'
    converter = RESEARCH / 'convert_popc_pairs.py'
    for path, key in ((topology, 'source_topology_sha256'), (coordinates, 'source_coordinates_sha256'),
                      (converter, 'converter_sha256')):
        if phase2.sha(path) != protocol[key]:
            raise ValueError(f'prospective input hash differs: {path}')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    historical = GATE / 'full-popc-conversion-reconstruction.json'
    output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', PROTOCOL, phase2.PROFILE,
             topology, coordinates, converter, RESEARCH / 'audit_pairs_nb.py',
             RESEARCH / 'audit_popc_topology.py', historical]
    pins = phase2.snapshot_sources(files, output)
    commit = subprocess.check_output(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'], text=True).strip()
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins, 'source_commit': commit,
              'reference_versions': versions, 'scope': protocol['interpretation']}
    try:
        directory = output / 'converted'
        directory.mkdir()
        command = [sys.executable, str(converter), str(topology), str(coordinates), str(directory)]
        report['command'] = command
        started = time.monotonic()
        with (output / 'converter.json').open('x') as stdout, (output / 'converter.stderr').open('x') as stderr:
            child = subprocess.run(command, stdout=stdout, stderr=stderr, timeout=600, check=False,
                                   env={**os.environ, 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'})
        report.update(exit_code=child.returncode, elapsed_seconds=time.monotonic()-started)
        if child.returncode:
            raise RuntimeError('converter failed; see retained stderr')
        result = phase2.load_json((output / 'converter.json').read_text())
        if result['restored_source_pairs'] != 45568:
            raise ValueError('source pair count differs')
        old = phase2.load_json(historical.read_text())
        report['converter_result'] = result
        report['comparison_to_historical'] = {}
        for name in ('popc-pairs-raw.prmtop', 'popc-pairs-normalized.prmtop', 'popc-pairs.inpcrd'):
            digest = phase2.sha(directory / name)
            if digest != result['files'][name]['sha256']:
                raise ValueError(f'converter output hash differs: {name}')
            report['comparison_to_historical'][name] = {'sha256': digest,
                'historical_sha256': old['files'][name]['sha256'],
                'byte_identical': digest == old['files'][name]['sha256']}
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('a pinned source or input changed during conversion')
        report['status'] = 'local_conversion_completed_unqualified'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'local_conversion_completed_unqualified' else 1


if __name__ == '__main__':
    raise SystemExit(main())
