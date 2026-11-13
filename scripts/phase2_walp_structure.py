#!/usr/bin/env python3
"""Describe WALP23 orientation, backbone torsions and Trp positions per frame."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from openmm.app import AmberPrmtopFile

import phase2
from phase2_membrane_structure_diagnostic import atom_mapping, circular_mean, split_leaflets
from phase2_membrane_structure_series import rows

SEQUENCE = ('GLY', 'TRP', 'TRP', 'LEU', 'ALA', 'LEU', 'ALA', 'LEU', 'ALA', 'LEU', 'ALA',
            'LEU', 'ALA', 'LEU', 'ALA', 'LEU', 'ALA', 'LEU', 'ALA', 'LEU', 'TRP', 'TRP', 'ALA')


def mapping(topology):
    residues = list(topology.residues())
    names = [r.name for r in residues]
    matches = [i for i in range(len(names)-len(SEQUENCE)+1)
               if tuple(names[i:i+len(SEQUENCE)]) == SEQUENCE]
    if len(matches) != 1:
        raise ValueError('expected exactly one WALP23 sequence in topology')
    peptide = []
    for residue in residues[matches[0]:matches[0]+len(SEQUENCE)]:
        atoms = {}
        for atom in residue.atoms():
            if atom.name in atoms:
                raise ValueError('duplicate atom in peptide residue')
            atoms[atom.name] = atom.index
        if not {'N', 'CA', 'C'} <= atoms.keys() or (residue.name == 'TRP' and 'NE1' not in atoms):
            raise ValueError('peptide backbone or tryptophan atom missing')
        peptide.append(atoms)
    return peptide


def minimum_image(delta, box):
    return delta-box*np.rint(delta/box)


def dihedral(points, box):
    p0, p1, p2, p3 = points
    b0 = -minimum_image(p1-p0, box)
    b1 = minimum_image(p2-p1, box)
    b2 = minimum_image(p3-p2, box)
    length = np.linalg.norm(b1)
    if length < 1e-10:
        raise ValueError('degenerate backbone bond')
    axis = b1/length
    v, w = b0-np.dot(b0, axis)*axis, b2-np.dot(b2, axis)*axis
    if min(np.linalg.norm(v), np.linalg.norm(w)) < 1e-10:
        raise ValueError('degenerate backbone torsion')
    return float(np.degrees(np.arctan2(np.dot(np.cross(axis, v), w), np.dot(v, w))))


def measure(frame, peptide, phosphorus, leaflets):
    q, box = np.asarray(frame['positions_nm'], dtype=float), np.asarray(frame['box_nm'], dtype=float)
    if (q.ndim != 2 or q.shape[1] != 3 or box.shape != (3,) or not np.isfinite(q).all()
            or not np.isfinite(box).all() or np.any(box <= 0)):
        raise ValueError('invalid coordinates or orthorhombic box')
    ca = q[[r['CA'] for r in peptide]]
    increments = minimum_image(np.diff(ca, axis=0), box)
    distances = np.linalg.norm(increments, axis=1)
    if np.any(distances < .2) or np.any(distances > .5):
        raise ValueError('invalid neighboring peptide CA distances')
    unwrapped = np.vstack((ca[0], ca[0]+np.cumsum(increments, axis=0)))
    # Residue ordinals are one-based: compare centers of CA 4-6 and 18-20.
    axis = np.mean(unwrapped[17:20], axis=0)-np.mean(unwrapped[3:6], axis=0)
    length = np.linalg.norm(axis)
    if length < 1e-10:
        raise ValueError('degenerate peptide axis')
    cos_angle = min(1., abs(float(axis[2]/length)))
    result = {'step': frame['step'], 'time_ps': frame['time_ps'],
              'helix_axis_tilt_deg': math.degrees(math.acos(cos_angle)),
              'helix_axis_length_nm': float(length)}
    for i in range(1, len(peptide)-1):
        prev, here, nxt = peptide[i-1:i+2]
        result[f'phi_{i+1}_deg'] = dihedral(q[[prev['C'], here['N'], here['CA'], here['C']]], box)
        result[f'psi_{i+1}_deg'] = dihedral(q[[here['N'], here['CA'], here['C'], nxt['N']]], box)
    means = [circular_mean(q[phosphorus[leaf], 2], box[2]) for leaf in leaflets]
    for i in (1, 2, 20, 21):
        z = q[peptide[i]['NE1'], 2]
        signed = [(z-m+box[2]/2) % box[2]-box[2]/2 for m in means]
        result[f'trp_{i+1}_ne1_nearest_phosphorus_distance_nm'] = float(min(map(abs, signed)))
        result[f'trp_{i+1}_ne1_signed_to_leaflet_1_nm'] = float(signed[0])
        result[f'trp_{i+1}_ne1_signed_to_leaflet_2_nm'] = float(signed[1])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--topology', type=Path, required=True)
    parser.add_argument('--frames', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    topology_path, frames_path, output = args.topology.resolve(), args.frames.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'equilibration_status': 'not_assessed',
              'scope': 'Descriptive WALP23 saved-frame geometry; no physical or equilibration acceptance.',
              'definitions': 'CA axis from mean residues 4-6 to mean 18-20, acute tilt to +z; '
                             'phi/psi residues 2-22; four Trp NE1 distances to fixed initial leaflet '
                             'circular phosphorus means. Residue ordinals exclude caps.',
              'limitations': 'Orthorhombic box, z-normal, equal fixed leaflets, short-axis unwrap, '
                             'no spectral forward model, no sampling or acceptance criteria.'}
    try:
        inputs = [Path(__file__).resolve(), Path(phase2.__file__).resolve(),
                  Path(__file__).with_name('phase2_membrane_structure_diagnostic.py').resolve(),
                  Path(__file__).with_name('phase2_membrane_structure_series.py').resolve(),
                  topology_path, frames_path]
        pins = {str(path): phase2.sha(path) for path in inputs}
        topology = AmberPrmtopFile(str(topology_path)).topology
        peptide = mapping(topology)
        protocol_path = Path(__file__).resolve().parents[1]/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/membrane-structure-diagnostic-v1.json'
        pins[str(protocol_path)] = phase2.sha(protocol_path)
        phosphorus, _ = atom_mapping(topology, phase2.load_json(protocol_path.read_text()))
        count, leaflets = 0, None
        path = output/'walp-observables.csv'
        with frames_path.open() as stream, path.open('x', newline='') as out:
            writer = None
            for frame in rows(stream, topology.getNumAtoms()):
                if leaflets is None:
                    leaflets = split_leaflets(np.asarray(frame['positions_nm'])[phosphorus, 2], frame['box_nm'][2])
                values = measure(frame, peptide, phosphorus, leaflets)
                if writer is None:
                    writer = csv.DictWriter(out, fieldnames=list(values))
                    writer.writeheader()
                writer.writerow(values)
                count += 1
        if not count:
            raise ValueError('frame series is empty')
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('analysis input changed')
        report.update(status='descriptive_walp_series_completed', frames=count,
                      input_sha256=pins, observables_sha256=phase2.sha(path))
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'frames', 'equilibration_status')}))
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
