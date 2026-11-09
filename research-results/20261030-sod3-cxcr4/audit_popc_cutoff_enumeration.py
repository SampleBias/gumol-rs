#!/usr/bin/env python3
"""Exhaustively cross-check optimized POPC cutoff correction enumeration."""
import argparse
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
import validate_ewald_lj_baseline_correction as correction
import validate_pme_amber_popc_reference as bounded
import validate_popc_baseline_cutoff_pressure as optimized
import validate_popc_molecular_pressure as reference

ROOT, GATE = base.ROOT, base.GATE
PROTOCOL = GATE/'POPC_CUTOFF_ENUMERATION_AUDIT_PROTOCOL.md'
REPORT = GATE/'popc-cutoff-enumeration-audit.json'
PRIOR = GATE/'popc-baseline-cutoff-pressure.json'
TOP, CRD = reference.TOP, reference.CRD


def scalar_pair_energy(distance, qi, qj, si, sj, ei, ej):
    sigma = .5*(float(si)+float(sj))
    epsilon = math.sqrt(float(ei)*float(ej))
    ratio = sigma/float(distance)
    return (4*epsilon*(ratio**12-ratio**6)
            + correction.COULOMB*float(qi)*float(qj)*math.erfc(correction.ALPHA*float(distance))/float(distance))


def exhaustive(top, state):
    data, amber, _, _, box, _, whole, centers, _ = reference.load_state(top, state)
    system = amber.createSystem(nonbondedMethod=app.Ewald, nonbondedCutoff=1*unit.nanometer,
                                constraints=None, rigidWater=False, ewaldErrorTolerance=1e-10)
    nb = next(force for force in system.getForces() if isinstance(force, mm.NonbondedForce))
    params = [nb.getParticleParameters(i) for i in range(len(whole))]
    charge = np.array([p[0].value_in_unit(unit.elementary_charge) for p in params])
    sigma = np.array([p[1].value_in_unit(unit.nanometer) for p in params])
    epsilon = np.array([p[2].value_in_unit(unit.kilojoule_per_mole) for p in params])
    exceptions = set()
    for k in range(nb.getNumExceptions()):
        i, j, _, _, _ = nb.getExceptionParameters(k)
        exceptions.add((min(i, j), max(i, j)))
    if not all(np.isfinite(a).all() for a in (charge, sigma, epsilon)) or np.any(epsilon < 0):
        raise ValueError('invalid nonbonded parameters')
    if scalar_pair_energy(1., 0., 0., .3, .3, 0., .4) != 0.:
        raise ValueError('zero-interaction negative control failed')
    if not (abs(scalar_pair_energy(1., .5, -.5, .3, .3, .4, .4)) > 1e-6):
        raise ValueError('active-interaction positive control failed')

    result = []
    for axis in range(3):
        fast = {item['strain']: item for item in optimized.pair_corrections(top, state, axis)}
        brute = {strain: {} for strain in optimized.STRAINS}
        for i in range(len(whole)-1):
            raw, shift = whole[i+1:]-whole[i], centers[i+1:]-centers[i]
            base_delta = raw-box*np.rint(raw/box)
            baseline = np.linalg.norm(base_delta, axis=1)
            active = ((charge[i] != 0) & (charge[i+1:] != 0)) | ((epsilon[i] != 0) & (epsilon[i+1:] != 0))
            for strain in optimized.STRAINS:
                distances = []
                for sign in (1., -1.):
                    transformed, newbox = raw.copy(), box.copy()
                    transformed[:, axis] += sign*strain*shift[:, axis]
                    newbox[axis] *= 1+sign*strain
                    transformed -= newbox*np.rint(transformed/newbox)
                    distances.append(np.linalg.norm(transformed, axis=1))
                inside = baseline < 1.
                flags = active & ((inside != (distances[0] < 1.)) | (inside != (distances[1] < 1.)))
                for offset in np.flatnonzero(flags):
                    j = i+1+int(offset)
                    if (i, j) in exceptions:
                        continue
                    if abs(float(baseline[offset])-1.) <= 1e-12:
                        raise ValueError('ambiguous baseline cutoff membership')
                    plus, minus = (float(values[offset]) for values in distances)
                    uplus = scalar_pair_energy(plus, charge[i], charge[j], sigma[i], sigma[j], epsilon[i], epsilon[j])
                    uminus = scalar_pair_energy(minus, charge[i], charge[j], sigma[i], sigma[j], epsilon[i], epsilon[j])
                    adjustment = ((int(inside[offset])-int(plus < 1.))*uplus
                                  - (int(inside[offset])-int(minus < 1.))*uminus)
                    brute[strain][(i, j)] = adjustment
        for strain in optimized.STRAINS:
            fast_map = {tuple(row['atoms_zero_based']): row['difference_adjustment_kj_mol']
                        for row in fast[strain]['pairs']}
            slow_map = brute[strain]
            if len(fast_map) != fast[strain]['count']:
                raise ValueError('duplicate optimized crossing pair')
            common = fast_map.keys() & slow_map.keys()
            max_error = max((abs(fast_map[pair]-slow_map[pair]) for pair in common), default=0.)
            sum_error = abs(math.fsum(fast_map.values())-math.fsum(slow_map.values()))
            passed = bool(fast_map.keys() == slow_map.keys() and len(slow_map) > 0
                          and max_error < 1e-12 and sum_error < 1e-10)
            result.append({'axis': axis, 'strain': strain, 'optimized_pairs': len(fast_map),
                           'exhaustive_pairs': len(slow_map), 'missing_pairs': len(slow_map.keys()-fast_map.keys()),
                           'extra_pairs': len(fast_map.keys()-slow_map.keys()),
                           'max_pair_error_kj_mol': max_error, 'sum_error_kj_mol': sum_error,
                           'passed': passed})
    return {'particles': len(whole), 'molecules': data['molecules'], 'controls_passed': True,
            'checks': result, 'passed': all(item['passed'] for item in result)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker', action='store_true')
    parser.add_argument('--state', type=Path)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(exhaustive(TOP, args.state), allow_nan=False))
        return
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    previous = json.loads(PRIOR.read_text())
    if previous['status'] != 'passed':
        raise ValueError('expected passing corrected-pressure follow-up')
    paths = [PROTOCOL, PRIOR, Path(__file__).resolve(), Path(optimized.__file__).resolve(),
             Path(reference.__file__).resolve(), Path(correction.__file__).resolve(),
             Path(bounded.__file__).resolve(), Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve(),
             reference.BINARY, reference.EXAMPLE, TOP, CRD]
    for path in (reference.BINARY, reference.EXAMPLE, TOP, CRD):
        if previous['input_sha256'].get(str(path)) != base.sha(path):
            raise ValueError(f'previous input differs: {path}')
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        for path in sorted((ROOT/crate/'src').rglob('*.rs')):
            if previous['input_sha256'].get(str(path)) != base.sha(path):
                raise ValueError(f'previous source differs: {path}')
            paths.append(path)
    pins = {str(path): base.sha(path) for path in paths}
    report = {'schema_version': 1, 'kind': 'popc-cutoff-enumeration-audit', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version, 'numpy_version': np.__version__,
              'limits': {'wall_seconds_per_calculation': 120, 'address_space_bytes': 2*1024**3},
              'failure': None, 'limitations': 'Single related cropped state; enumeration audit only.'}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    bounded.TIMEOUT = 120
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-popc-exhaustive-') as name:
            directory = Path(name)
            state, err = directory/'state.json', directory/'state.err'
            report['gumol_run'] = bounded.bounded([str(reference.BINARY), str(TOP), str(CRD)], state, err, env)
            if report['gumol_run']['exit_code'] != 0 or report['gumol_run']['timed_out']:
                raise ValueError(f'Gumol state failed: {err.read_text(errors="replace")[-2000:]}')
            output, err = directory/'audit.json', directory/'audit.err'
            command = [sys.executable, str(Path(__file__).resolve()), '--worker', '--state', str(state)]
            report['audit_run'] = bounded.bounded(command, output, err, env)
            if report['audit_run']['exit_code'] != 0 or report['audit_run']['timed_out']:
                raise ValueError(f'exhaustive audit failed: {err.read_text(errors="replace")[-2000:]}')
            report['result'] = json.loads(output.read_text())
        if any(base.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input changed during exhaustive audit')
        report['status'] = 'passed' if report['result']['passed'] else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'], 'result': report.get('result')}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
