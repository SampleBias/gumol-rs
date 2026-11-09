#!/usr/bin/env python3
"""Audit nonbonded cutoff crossings under molecular-centroid strain."""
import argparse
from collections import deque
import json
import math
import os
from pathlib import Path
import sys
import tempfile

import numpy as np
import openmm as mm
from openmm import app, unit

import validate_ewald_charge_virial as base
import validate_pme_amber_popc_reference as bounded
import validate_popc_postconstraint_reference as previous

ROOT, GATE = base.ROOT, base.GATE
PROTOCOL = GATE/'POPC_MOLECULAR_STRAIN_AUDIT_PROTOCOL.md'
REPORT = GATE/'popc-molecular-strain-audit.json'
STEPS = (1e-5, 1e-6, 1e-7, 1e-8)
CUTOFF = 1.0


def crossing_flags(delta, centroid_delta, box, axis, epsilon):
    plus, minus = delta.copy(), delta.copy()
    plus[:, axis] += epsilon*centroid_delta[:, axis]
    minus[:, axis] -= epsilon*centroid_delta[:, axis]
    box_plus, box_minus = box.copy(), box.copy()
    box_plus[axis] *= 1+epsilon
    box_minus[axis] *= 1-epsilon
    plus -= box_plus*np.rint(plus/box_plus)
    minus -= box_minus*np.rint(minus/box_minus)
    return (np.linalg.norm(plus, axis=1) < CUTOFF) != (np.linalg.norm(minus, axis=1) < CUTOFF)


def scalar_crossing(delta, centroid_delta, box, axis, epsilon):
    distances = []
    for sign in (1., -1.):
        d, b = delta.copy(), box.copy()
        d[axis] += sign*epsilon*centroid_delta[axis]
        b[axis] *= 1+sign*epsilon
        d -= b*np.rint(d/b)
        distances.append(math.sqrt(sum(float(x)*float(x) for x in d)))
    return (distances[0] < CUTOFF) != (distances[1] < CUTOFF)


def molecule_images(topology, positions, box, expected_count):
    count = len(positions)
    adjacency = [[] for _ in range(count)]
    for bond in topology.bonds():
        i, j = bond.atom1.index, bond.atom2.index
        if i == j or min(i, j) < 0 or max(i, j) >= count:
            raise ValueError('invalid topology bond')
        adjacency[i].append(j)
        adjacency[j].append(i)
    for neighbors in adjacency:
        neighbors.sort()
    whole = np.zeros_like(positions)
    group_id = np.full(count, -1, dtype=int)
    centroids = []
    for start in range(count):
        if group_id[start] >= 0:
            continue
        group = len(centroids)
        group_id[start] = group
        whole[start] = positions[start]
        queue, members = deque([start]), []
        while queue:
            i = queue.popleft()
            members.append(i)
            for j in adjacency[i]:
                raw = positions[j]-positions[i]
                delta = raw-box*np.rint(raw/box)
                if np.any(np.abs(np.abs(delta)-box/2) < 1e-9):
                    raise ValueError('ambiguous periodic bond')
                if not np.isfinite(delta).all() or np.linalg.norm(delta) < 1e-12:
                    raise ValueError('invalid periodic bond')
                candidate = whole[i]+delta
                if group_id[j] >= 0:
                    if group_id[j] != group or np.max(np.abs(candidate-whole[j])) > 1e-8:
                        raise ValueError('inconsistent periodic bond cycle')
                else:
                    group_id[j] = group
                    whole[j] = candidate
                    queue.append(j)
        members.sort()
        if members != list(range(members[0], members[-1]+1)):
            raise ValueError('noncontiguous topology molecule')
        centroids.append(np.mean(whole[members], axis=0))
    if len(centroids) != expected_count:
        raise ValueError(f'molecule count differs: {len(centroids)} vs {expected_count}')
    return whole, np.asarray(centroids)[group_id], group_id


def audit(top, state_path):
    data = json.loads(state_path.read_text())
    if data.get('schema_version') != 1 or data.get('atoms') != 8273 or data.get('constraints', 0) <= 0 or data.get('completed_steps') != 1:
        raise ValueError('invalid or incomplete regenerated Gumol state')
    q = np.asarray(data['positions_nm'], dtype=float)
    box = np.asarray(data['initial_cell_nm'], dtype=float)
    if q.shape != (8273, 3) or box.shape != (3,) or not np.isfinite(q).all() or not np.isfinite(box).all() or np.min(box) <= 2*CUTOFF:
        raise ValueError('invalid saved state or cell')
    amber = app.AmberPrmtopFile(str(top))
    whole, centers, groups = molecule_images(amber.topology, q, box, data['molecules'])
    system = amber.createSystem(nonbondedMethod=app.Ewald, nonbondedCutoff=1*unit.nanometer,
                                constraints=None, rigidWater=False, ewaldErrorTolerance=1e-9)
    forces = [force for force in system.getForces() if isinstance(force, mm.NonbondedForce)]
    if len(forces) != 1:
        raise ValueError('expected a single nonbonded force')
    nonbonded = forces[0]
    parameters = [nonbonded.getParticleParameters(i) for i in range(len(q))]
    charges = np.array([p[0].value_in_unit(unit.elementary_charge) for p in parameters])
    epsilon = np.array([p[2].value_in_unit(unit.kilojoule_per_mole) for p in parameters])
    if not np.isfinite(charges).all() or not np.isfinite(epsilon).all() or np.any(epsilon < 0):
        raise ValueError('invalid particle parameters')
    exclusions = set()
    for k in range(nonbonded.getNumExceptions()):
        i, j, _, _, _ = nonbonded.getExceptionParameters(k)
        exclusions.add((min(i, j), max(i, j)))

    positive = crossing_flags(np.array([[1., 0., 0.]]), np.array([[.2, 0., 0.]]),
                              np.array([3., 3., 3.]), 0, 1e-5)
    negative = crossing_flags(np.array([[.9, 0., 0.]]), np.array([[.2, 0., 0.]]),
                              np.array([3., 3., 3.]), 0, 1e-5)
    if not bool(positive[0]) or bool(negative[0]):
        raise ValueError('synthetic crossing controls failed')

    counts = {(step, axis): {'all_pairs': 0, 'ordinary_active_pairs': 0, 'examples': []}
              for step in STEPS for axis in range(3)}
    nearest = {'gap_nm': float('inf')}
    scalar_checks = 0
    margin = 1e-12
    for i in range(len(q)-1):
        raw = whole[i+1:]-whole[i]
        center_delta = centers[i+1:]-centers[i]
        lattice = np.rint(raw/box)
        distance = np.linalg.norm(raw-box*lattice, axis=1)
        active = ((charges[i] != 0) & (charges[i+1:] != 0)) | ((epsilon[i] != 0) & (epsilon[i+1:] != 0))
        possible_nearest = np.flatnonzero(active & (np.abs(distance-CUTOFF) < nearest['gap_nm']))
        if possible_nearest.size:
            for offset in possible_nearest[np.argsort(np.abs(distance[possible_nearest]-CUTOFF))]:
                j = i+1+int(offset)
                if (i, j) not in exclusions:
                    nearest = {'gap_nm': float(abs(distance[offset]-CUTOFF)),
                               'distance_nm': float(distance[offset]), 'atoms_zero_based': [i, j]}
                    break
        for axis in range(3):
            shift_bound = STEPS[0]*np.abs(center_delta[:, axis]-lattice[:, axis]*box[axis])
            if float(np.max(shift_bound)) >= float(np.min(box)/2-CUTOFF)-1e-8:
                raise ValueError('strain too large to certify minimum-image candidates')
            candidates = np.flatnonzero(np.abs(distance-CUTOFF) <= shift_bound+margin)
            if not len(candidates):
                continue
            for step in STEPS:
                flags = crossing_flags(raw[candidates], center_delta[candidates], box, axis, step)
                chosen = candidates[flags]
                item = counts[(step, axis)]
                item['all_pairs'] += len(chosen)
                for offset in chosen:
                    j = i+1+int(offset)
                    if active[offset] and (i, j) not in exclusions:
                        item['ordinary_active_pairs'] += 1
                        if len(item['examples']) < 5:
                            item['examples'].append([i, j])
                if i < 100 or len(chosen):
                    for offset, expected in zip(candidates[:10], flags[:10]):
                        if bool(expected) != scalar_crossing(raw[offset], center_delta[offset], box, axis, step):
                            raise ValueError('vector/scalar crossing mismatch')
                        scalar_checks += 1
    if not math.isfinite(nearest['gap_nm']) or scalar_checks == 0:
        raise ValueError('no valid nearest pair or scalar cross-checks')
    return {'particles': len(q), 'molecules': int(len(set(groups))), 'exceptions': len(exclusions),
            'initial_cell_nm': box.tolist(), 'closest_active_pair': nearest, 'scalar_checks': scalar_checks,
            'synthetic_positive_control': True, 'synthetic_negative_control': True,
            'counts': [{'strain': step, 'axis': axis, **counts[(step, axis)]} for step in STEPS for axis in range(3)]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker', action='store_true')
    parser.add_argument('--top', type=Path)
    parser.add_argument('--state', type=Path)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(audit(args.top, args.state), allow_nan=False))
        return
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    old = json.loads(previous.REPORT.read_text())
    if old['status'] != 'passed':
        raise ValueError('previous postconstraint reference did not pass')
    required = [previous.BINARY, previous.EXAMPLE]
    for seed in previous.SEEDS:
        required += [previous.ARCHIVE/str(seed)/'popc-smoke.prmtop', previous.ARCHIVE/str(seed)/'popc-smoke.inpcrd']
    for path in required:
        if old['input_sha256'].get(str(path)) != base.sha(path):
            raise ValueError(f'prior input identity differs: {path}')
    paths = [PROTOCOL, previous.REPORT, Path(__file__).resolve(), Path(previous.__file__).resolve(),
             Path(bounded.__file__).resolve(), Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve(), *required]
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        for path in sorted((ROOT/crate/'src').rglob('*.rs')):
            if old['input_sha256'].get(str(path)) != base.sha(path):
                raise ValueError(f'prior source identity differs: {path}')
            paths.append(path)
    pins = {str(path): base.sha(path) for path in paths}
    report = {'schema_version': 1, 'kind': 'popc-molecular-strain-audit', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version, 'numpy_version': np.__version__,
              'limits': {'wall_seconds_per_calculation': 120, 'address_space_bytes': 2*1024**3},
              'cases': [], 'failure': None,
              'limitations': 'Related cropped static states; no pressure or membrane validation.'}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    bounded.TIMEOUT = 120
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-popc-molecular-audit-') as name:
            directory = Path(name)
            for seed in previous.SEEDS:
                case = {'seed': seed, 'failure': None}
                report['cases'].append(case)
                try:
                    top = previous.ARCHIVE/str(seed)/'popc-smoke.prmtop'
                    crd = previous.ARCHIVE/str(seed)/'popc-smoke.inpcrd'
                    state, err = directory/f'{seed}-state.json', directory/f'{seed}-state.err'
                    run = bounded.bounded([str(previous.BINARY), str(top), str(crd)], state, err, env)
                    case['gumol_run'] = run
                    case['gumol_stderr'] = err.read_text(errors='replace')[-4000:]
                    if run['exit_code'] != 0 or run['timed_out']:
                        raise ValueError('Gumol state regeneration failed or timed out')
                    output, worker_err = directory/f'{seed}-audit.json', directory/f'{seed}-audit.err'
                    command = [sys.executable, str(Path(__file__).resolve()), '--worker', '--top', str(top), '--state', str(state)]
                    worker_run = bounded.bounded(command, output, worker_err, env)
                    case['audit_run'] = worker_run
                    if worker_run['exit_code'] != 0 or worker_run['timed_out']:
                        raise ValueError(f'audit worker failed: {worker_err.read_text(errors="replace")[-2500:]}')
                    case['audit'] = json.loads(output.read_text())
                    case['completed'] = True
                except Exception as exc:
                    case['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
                    case['completed'] = False
                print(json.dumps({'seed': seed, 'completed': case['completed'], 'failure': case['failure'],
                                  'counts': case.get('audit', {}).get('counts')}), flush=True)
        if any(base.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input changed during audit')
        report['status'] = 'completed' if len(report['cases']) == 3 and all(c['completed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    if report['status'] != 'completed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
