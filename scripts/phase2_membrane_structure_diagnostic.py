#!/usr/bin/env python3
"""Describe membrane structure on two retained short pressure controls."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from openmm.app import AmberPrmtopFile
import phase2
from phase2_fresh_membrane_pressure import BASE, GATE, RECOVERY, ROOT

PROTOCOL = GATE/'membrane-structure-diagnostic-v1.json'
NATIVE = RECOVERY/'matched-membrane-native-v1'


def circular_mean(values, length):
    mean = np.mean(np.exp(2j*np.pi*np.asarray(values)/length))
    if abs(mean) < 0.1:
        raise ValueError('leaflet phosphorus positions do not have a clear circular mean')
    return float(np.angle(mean)*length/(2*np.pi) % length)


def split_leaflets(z, length):
    wrapped = np.mod(z, length)
    if len(wrapped) < 2 or len(wrapped) % 2:
        raise ValueError('equal leaflet initialization requires an even lipid count')
    sorted_values = np.sort(wrapped)
    gaps = np.diff(np.r_[sorted_values, sorted_values[0]+length])
    start = sorted_values[(int(np.argmax(gaps))+1) % len(wrapped)]
    order = np.argsort((wrapped-start) % length)
    return order[:len(order)//2], order[len(order)//2:]


def atom_mapping(topology, protocol):
    groups = {name: [] for name in protocol['lipid_residue_names']}
    for residue in topology.residues():
        if residue.name in groups:
            atoms = {}
            for atom in residue.atoms():
                if atom.name in atoms:
                    raise ValueError('duplicate atom name in lipid residue')
                atoms[atom.name] = atom.index
            groups[residue.name].append(atoms)
    count = len(groups['PC'])
    if count == 0 or count % 2 or any(len(group) != count for group in groups.values()):
        raise ValueError('unexpected lipid residue counts')
    phosphorus = np.array([a[protocol['phosphorus_atom']] for a in groups['PC']], dtype=int)
    pairs = {f'{chain}_{carbon}': np.array([(a[carbon], a[hydrogen]) for a in groups[chain]], dtype=int)
             for chain in ('PA', 'OL') for carbon, hydrogen in protocol['tail_sites']}
    return phosphorus, pairs


def measure(positions, box, phosphorus, pairs, leaflets):
    pos = np.asarray(positions, dtype=float)
    box = np.asarray(box, dtype=float)
    if (pos.ndim != 2 or pos.shape[1] != 3 or box.shape != (3,)
            or not np.isfinite(pos).all() or not np.isfinite(box).all() or np.any(box <= 0)):
        raise ValueError('invalid coordinates or orthorhombic box')
    z = pos[phosphorus, 2]
    left, right = leaflets
    a, b = circular_mean(z[left], box[2]), circular_mean(z[right], box[2])
    distance = abs((b-a+box[2]/2) % box[2]-box[2]/2)
    da = np.abs((z-a+box[2]/2) % box[2]-box[2]/2)
    db = np.abs((z-b+box[2]/2) % box[2]-box[2]/2)
    values = {'projected_box_area_per_lipid_nm2': float(2*box[0]*box[1]/len(phosphorus)),
              'phosphorus_leaflet_separation_nm': float(distance),
              'phosphorus_nearer_opposite_leaflet_mean': int(np.count_nonzero(da[left] > db[left])
                                                              + np.count_nonzero(db[right] > da[right]))}
    for name, indices in pairs.items():
        delta = pos[indices[:, 1]]-pos[indices[:, 0]]
        delta -= box*np.rint(delta/box)
        norm2 = np.sum(delta*delta, axis=1)
        if np.min(norm2) < .005 or np.max(norm2) > .02:
            raise ValueError(f'invalid C-H bond geometry for {name}')
        values['signed_ch_order_'+name] = float(np.mean((3*delta[:, 2]**2/norm2-1)/2))
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    manifest_path = NATIVE/'manifest.json'
    if phase2.sha(manifest_path) != protocol['native_manifest_sha256']:
        raise ValueError('native manifest differs from the prespecified input')
    manifest = phase2.load_json(manifest_path.read_text())
    if manifest['status'] != 'native_trajectories_and_schedules_captured':
        raise ValueError('native trajectory capture did not complete')
    tops = {'popc': BASE/'full-popc-source/popc-pairs-normalized.prmtop',
            'walp': BASE/'walp-assembly-1/walp23-popc.prmtop'}
    captures = {name: NATIVE/name/'native/capture.json' for name in protocol['cases']}
    for name, path in captures.items():
        if phase2.sha(path) != manifest['output_sha256'][str(path.relative_to(NATIVE))]:
            raise ValueError(f'{name} capture differs from native manifest')
    for path in tops.values():
        if phase2.sha(path) != manifest['input_sha256'].get(str(path)):
            raise ValueError('topology differs from native manifest')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'],
              'limitations': protocol['limitations'], 'cases': []}
    try:
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py', PROTOCOL, manifest_path,
                 *tops.values(), *captures.values()]
        pins = phase2.snapshot_sources(files, output)
        report['input_sha256'] = pins
        for name in protocol['cases']:
            topology = AmberPrmtopFile(str(tops[name])).topology
            phosphorus, pairs = atom_mapping(topology, protocol)
            capture = phase2.load_json(captures[name].read_text())
            trials = capture['trials']
            if (capture['completed_steps'] != protocol['steps'] or len(trials) != protocol['steps']
                    or [x['step'] for x in trials] != list(range(1, protocol['steps']+1))):
                raise ValueError(f'{name} trajectory is incomplete')
            frames = [capture['initial']] + [x['state'] for x in trials]
            leaflets = split_leaflets(np.asarray(frames[0]['positions_nm'])[phosphorus, 2],
                                      frames[0]['box_nm'][2])
            rows = []
            for step, frame in enumerate(frames):
                result = measure(frame['positions_nm'], frame['box_nm'], phosphorus, pairs, leaflets)
                result['step'] = step
                result['time_ps'] = step*protocol['timestep_fs']/1000
                result['temperature_k'] = frame['temperature_k']
                rows.append(result)
            path = output/(name+'-observables.csv')
            with path.open('x', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            report['cases'].append({'name': name, 'lipids': len(phosphorus), 'frames': len(rows),
                                    'initial': rows[0], 'final': rows[-1],
                                    'max_nearer_opposite_leaflet_mean':
                                        max(x['phosphorus_nearer_opposite_leaflet_mean'] for x in rows)})
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('diagnostic input changed')
        report['status'] = 'descriptive_structure_diagnostic_completed'
        report['output_sha256'] = {p.name: phase2.sha(p) for p in output.glob('*.csv')}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'cases')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
