#!/usr/bin/env python3
"""Inspect H-bond geometry in a separately verified smoke capture."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import struct

import numpy as np
from openmm import app, unit


def decoded(value):
    if not isinstance(value, str) or len(value) != 16:
        raise ValueError('invalid binary64 value')
    result = struct.unpack('>d', bytes.fromhex(value))[0]
    if not math.isfinite(result):
        raise ValueError('non-finite binary64 value')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('capture', type=Path)
    parser.add_argument('--capture-sha256', required=True)
    args = parser.parse_args()
    data = args.capture.read_bytes()
    if hashlib.sha256(data).hexdigest() != args.capture_sha256:
        raise ValueError('capture differs from supplied pin')
    manifest = json.loads((args.fixture/'fixture.json').read_text())
    top, crd = args.fixture/'popc-smoke.prmtop', args.fixture/'popc-smoke.inpcrd'
    for path, key in ((top, 'topology_sha256'), (crd, 'coordinates_sha256')):
        if hashlib.sha256(path.read_bytes()).hexdigest() != manifest[key]:
            raise ValueError('fixture differs from manifest')
    envelope = json.loads(data)
    if hashlib.sha256(envelope['payload'].encode()).hexdigest() != envelope['sha256']:
        raise ValueError('capture payload digest mismatch')
    payload = json.loads(envelope['payload'])
    if payload['version'] != 6 or payload['kind'] != 'isolated-amber-capture':
        raise ValueError('unsupported capture format')
    bundle = json.loads(payload['bundle'])
    phase = bundle['phase']
    final_xyz = np.array([[decoded(x) for x in row] for row in phase['position_bits']])
    cell = np.array([[decoded(x) for x in row] for row in phase['cell_bits']])
    if cell.shape != (3, 3) or not np.allclose(cell, np.diag(np.diag(cell)), atol=1e-12):
        raise ValueError('expected orthorhombic cell')
    restart = app.AmberInpcrdFile(str(crd))
    initial_xyz = np.asarray(restart.positions.value_in_unit(unit.angstrom))
    if final_xyz.shape != initial_xyz.shape:
        raise ValueError('capture atom count differs')
    system = app.AmberPrmtopFile(str(top)).createSystem(nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)
    force = next(f for f in system.getForces() if type(f).__name__ == 'HarmonicBondForce')
    masses = [system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles())]
    pairs = []
    for i in range(force.getNumBonds()):
        a, b, r0, _ = force.getBondParameters(i)
        a, b = int(a), int(b)
        if min(masses[a], masses[b]) <= 2.1:
            pairs.append((a, b, r0.value_in_unit(unit.angstrom)))
    def summarize(xyz, box):
        values = []
        for a, b, target in pairs:
            delta = xyz[a]-xyz[b]
            delta -= box*np.rint(delta/box)
            actual = float(np.linalg.norm(delta))
            values.append((abs(actual-target)/target, a, b, actual, target))
        worst = max(values)
        return {'maximum_relative_error': worst[0], 'worst_atoms_zero_based': [worst[1], worst[2]],
                'worst_distance_angstrom': worst[3], 'target_angstrom': worst[4],
                'rms_relative_error': float(np.sqrt(np.mean([v[0]**2 for v in values])))}
    trace = bundle['frame_cells_bits']
    if len(trace) != 2:
        raise ValueError('this diagnostic requires two recorded cell frames')
    previous = np.array([[decoded(x) for x in row] for row in trace[0]])
    recorded_final = np.array([[decoded(x) for x in row] for row in trace[1]])
    if not np.allclose(previous, np.diag(np.diag(previous)), atol=1e-12) or not np.array_equal(recorded_final, cell):
        raise ValueError('cell trace disagrees with final phase')
    previous_box = np.diag(previous)
    final_box = np.diag(cell)
    if np.any(previous_box <= 0) or np.any(final_box <= 0):
        raise ValueError('nonpositive cell')
    scale = final_box / previous_box
    # The implementation scales positions and cell after the position
    # projection. Inverting that last affine transform reconstructs the
    # coordinates immediately before scaling, subject to floating-point error.
    before_scale = final_xyz / scale
    result = {'status': 'measured', 'capture_sha256': args.capture_sha256, 'hydrogen_bonds': len(pairs),
              'initial': summarize(initial_xyz, np.asarray(manifest['cell_angstrom'])),
              'final': summarize(final_xyz, np.diag(cell)),
              'last_cell_scale': scale.tolist(),
              'reconstructed_before_final_affine_scale': summarize(before_scale, previous_box),
              'scope': 'bond lengths at initial and final phases and algebraically reconstructed pre-scale coordinates; excludes water H-H',
              'verification': 'requires separate verify-diagnostic against a trusted record pin; this script checks the capture hash only'}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
