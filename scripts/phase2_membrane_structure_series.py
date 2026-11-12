#!/usr/bin/env python3
"""Describe structural observables from a saved JSON-lines membrane series.

Each line must contain step, time_ps, temperature_k, positions_nm and
orthorhombic box_nm.
This analyzes frames only; it does not certify dynamics or equilibration.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from openmm.app import AmberPrmtopFile
import phase2
from phase2_membrane_structure_diagnostic import PROTOCOL, atom_mapping, measure, split_leaflets


def rows(stream, atom_count):
    previous_step, previous_time = None, None
    for line in stream:
        frame = phase2.load_json(line)
        step, time, temperature = frame['step'], frame['time_ps'], frame['temperature_k']
        if (type(step) is not int or step < 0 or isinstance(time, bool)
                or not isinstance(time, (int, float)) or not math.isfinite(time) or time < 0
                or isinstance(temperature, bool) or not isinstance(temperature, (int, float))
                or not math.isfinite(temperature) or temperature <= 0
                or (previous_step is not None and (step <= previous_step or time <= previous_time))
                or len(frame['positions_nm']) != atom_count):
            raise ValueError('invalid, unordered or incomplete frame series')
        previous_step, previous_time = step, time
        yield frame


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--topology', type=Path, required=True)
    parser.add_argument('--frames', type=Path, required=True)
    parser.add_argument('--kind', choices=('popc', 'walp'), required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    topology_path, frames_path, output = args.topology.resolve(), args.frames.resolve(), args.output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'kind': args.kind,
              'scope': 'Descriptive saved-frame structural series only; no equilibration or physical acceptance.',
              'limitations': 'Fixed equal-sized initial leaflet labels and orthorhombic cells; one named C-H bond per site, not a full order profile. WALP projected box area per lipid includes peptide footprint. Sampling adequacy and equilibrated dynamics are not established by this tool.'}
    try:
        inputs = [Path(__file__).resolve(), Path(__file__).with_name('phase2_membrane_structure_diagnostic.py').resolve(),
                  Path(phase2.__file__).resolve(), PROTOCOL, topology_path, frames_path]
        hashes = {str(path): phase2.sha(path) for path in inputs}
        report['input_sha256'] = hashes
        topology = AmberPrmtopFile(str(topology_path)).topology
        phosphorus, pairs = atom_mapping(topology, protocol)
        count = 0
        leaflets = None
        first_time = last_time = None
        csv_path = output/'observables.csv'
        with frames_path.open() as input_stream, csv_path.open('x', newline='') as output_stream:
            writer = None
            for frame in rows(input_stream, topology.getNumAtoms()):
                positions = np.asarray(frame['positions_nm'], dtype=float)
                if leaflets is None:
                    leaflets = split_leaflets(positions[phosphorus, 2], frame['box_nm'][2])
                    first_time = frame['time_ps']
                values = {'step': frame['step'], 'time_ps': frame['time_ps'],
                          'temperature_k': frame['temperature_k'],
                          'box_volume_nm3': float(np.prod(frame['box_nm'])),
                          **measure(positions, frame['box_nm'], phosphorus, pairs, leaflets)}
                if writer is None:
                    writer = csv.DictWriter(output_stream, fieldnames=list(values))
                    writer.writeheader()
                writer.writerow(values)
                count += 1
                last_time = frame['time_ps']
        if count == 0:
            raise ValueError('frame series is empty')
        if any(phase2.sha(path) != digest for path, digest in hashes.items()):
            raise ValueError('input changed during analysis')
        report.update({'status': 'descriptive_series_completed', 'lipids': len(phosphorus),
                       'frames': count, 'first_time_ps': first_time, 'last_time_ps': last_time,
                       'observables_sha256': phase2.sha(csv_path),
                       'equilibration_status': 'not_assessed'})
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'frames', 'equilibration_status')}))
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
