#!/usr/bin/env python3
"""Compare POPC molecular pressure with baseline-aware cutoff corrections."""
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

import audit_popc_molecular_strain as audit
import fullstep_pressure_reference as prior
import validate_ewald_charge_virial as base
import validate_ewald_lj_baseline_correction as correction
import validate_pme_amber_popc_reference as bounded
import validate_popc_molecular_pressure as reference
import validate_popc_postconstraint_reference as previous

ROOT, GATE = base.ROOT, base.GATE
PROTOCOL = GATE/'POPC_BASELINE_CUTOFF_PRESSURE_PROTOCOL.md'
REPORT = GATE/'popc-baseline-cutoff-pressure.json'
RELATED = GATE/'popc-related-pressure-followup.json'
SYNTHETIC = GATE/'ewald-lj-baseline-correction.json'
SEEDS = (13061, 13079, 13093)
STRAINS = (1e-5, 5e-6)


def endpoint_distances(delta, centroid_delta, box, axis, epsilon):
    out = []
    for sign in (1., -1.):
        shifted, lengths = delta.copy(), box.copy()
        shifted[:, axis] += sign*epsilon*centroid_delta[:, axis]
        lengths[axis] *= 1+sign*epsilon
        shifted -= lengths*np.rint(shifted/lengths)
        out.append(np.linalg.norm(shifted, axis=1))
    return out


def pair_corrections(top, state_path, axis):
    data, amber, _, _, box, _, whole, centers, _ = reference.load_state(top, state_path)
    system = amber.createSystem(nonbondedMethod=app.Ewald, nonbondedCutoff=1*unit.nanometer,
                                constraints=None, rigidWater=False, ewaldErrorTolerance=1e-10)
    nonbonded = [force for force in system.getForces() if isinstance(force, mm.NonbondedForce)]
    if (len(nonbonded) != 1 or any(isinstance(force, mm.CustomNonbondedForce) for force in system.getForces())):
        raise ValueError('unsupported nonbonded force configuration')
    nb = nonbonded[0]
    if (nb.getUseSwitchingFunction() or nb.getNumParticleParameterOffsets() or
        nb.getNumExceptionParameterOffsets() or nb.getCutoffDistance().value_in_unit(unit.nanometer) != 1. or
        nb.getEwaldErrorTolerance() != 1e-10):
        raise ValueError('unsupported switching, offsets or reference settings')
    params = [nb.getParticleParameters(i) for i in range(len(whole))]
    charge = np.array([p[0].value_in_unit(unit.elementary_charge) for p in params])
    sigma = np.array([p[1].value_in_unit(unit.nanometer) for p in params])
    epsilon = np.array([p[2].value_in_unit(unit.kilojoule_per_mole) for p in params])
    if (not np.isfinite(charge).all() or not np.isfinite(sigma).all() or not np.isfinite(epsilon).all() or
        np.any(sigma < 0) or np.any(epsilon < 0)):
        raise ValueError('invalid nonbonded parameters')
    exceptions = set()
    for k in range(nb.getNumExceptions()):
        i, j, _, _, _ = nb.getExceptionParameters(k)
        exceptions.add((min(i, j), max(i, j)))
    pairs = {strain: [] for strain in STRAINS}
    for i in range(len(whole)-1):
        raw = whole[i+1:]-whole[i]
        shifts = centers[i+1:]-centers[i]
        lattice = np.rint(raw/box)
        r0 = np.linalg.norm(raw-box*lattice, axis=1)
        active = ((charge[i] != 0) & (charge[i+1:] != 0)) | ((epsilon[i] != 0) & (epsilon[i+1:] != 0))
        bound = STRAINS[0]*np.abs(shifts[:, axis]-lattice[:, axis]*box[axis])
        if np.max(bound) >= np.min(box)/2-1.-1e-8:
            raise ValueError('cannot certify cutoff-neighbor candidates')
        candidates = np.flatnonzero(active & (np.abs(r0-1.) <= bound+1e-12))
        if not len(candidates):
            continue
        for strain in STRAINS:
            plus, minus = endpoint_distances(raw[candidates], shifts[candidates], box, axis, strain)
            baseline = r0[candidates] < 1.
            mask = (baseline != (plus < 1.)) | (baseline != (minus < 1.))
            for item in np.flatnonzero(mask):
                offset = int(candidates[item])
                j = i+1+offset
                if (i, j) in exceptions:
                    continue
                if abs(float(r0[offset])-1.) <= 1e-12:
                    raise ValueError('baseline cutoff membership is ambiguous')
                rp, rm = float(plus[item]), float(minus[item])
                up = correction.pair_energy(rp, charge[i], charge[j], sigma[i], sigma[j], epsilon[i], epsilon[j])
                um = correction.pair_energy(rm, charge[i], charge[j], sigma[i], sigma[j], epsilon[i], epsilon[j])
                adjustment = correction.correct_difference(0., 0., bool(baseline[item]), rp < 1., rm < 1., up, um)
                pairs[strain].append({'atoms_zero_based': [i, j], 'baseline_nm': float(r0[offset]),
                    'plus_nm': rp, 'minus_nm': rm, 'baseline_inside': bool(baseline[item]),
                    'plus_inside': bool(rp < 1.), 'minus_inside': bool(rm < 1.),
                    'plus_pair_energy_kj_mol': up, 'minus_pair_energy_kj_mol': um,
                    'difference_adjustment_kj_mol': adjustment})
    return [{'strain': strain, 'count': len(pairs[strain]), 'pairs': pairs[strain],
             'difference_adjustment_kj_mol': math.fsum(pair['difference_adjustment_kj_mol'] for pair in pairs[strain])}
            for strain in STRAINS]


def worker(top, state, axis):
    reference.STRAINS = STRAINS
    result = reference.reference_axis(top, state, axis)
    corrections = pair_corrections(top, state, axis)
    data = json.loads(state.read_text())
    volume = float(np.prod(np.asarray(data['initial_cell_nm'], dtype=float)))
    for estimate, item in zip(result['estimates'], corrections):
        if estimate['strain'] != item['strain']:
            raise ValueError('strain ordering differs')
        denominator = 2*item['strain']*volume
        estimate['raw_pressure_bar'] = estimate['pressure_bar']
        estimate['pressure_bar'] -= item['difference_adjustment_kj_mol']/denominator*prior.CONVERSION
        estimate['cutoff_correction'] = item
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--worker', action='store_true')
    parser.add_argument('--top', type=Path)
    parser.add_argument('--state', type=Path)
    parser.add_argument('--axis', type=int)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(worker(args.top, args.state, args.axis), allow_nan=False))
        return
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    first = json.loads(reference.REPORT.read_text())
    related = json.loads(RELATED.read_text())
    synthetic = json.loads(SYNTHETIC.read_text())
    if first['status'] != 'passed' or related['status'] != 'failed' or synthetic['status'] != 'passed':
        raise ValueError('expected prior pass, related failure and synthetic correction pass')
    old = json.loads(previous.REPORT.read_text())
    paths = [PROTOCOL, reference.REPORT, RELATED, SYNTHETIC, previous.REPORT,
             Path(__file__).resolve(), Path(reference.__file__).resolve(), Path(audit.__file__).resolve(),
             Path(correction.__file__).resolve(), Path(bounded.__file__).resolve(), Path(prior.__file__).resolve(),
             Path(mm.__file__).resolve(), Path(mm._openmm.__file__).resolve(), reference.EXAMPLE,
             reference.BINARY, ROOT/'Cargo.lock']
    for path in (reference.EXAMPLE, reference.BINARY):
        if first['input_sha256'].get(str(path)) != base.sha(path):
            raise ValueError(f'first reference input differs: {path}')
    for seed in SEEDS:
        for name in ('popc-smoke.prmtop', 'popc-smoke.inpcrd'):
            path = previous.ARCHIVE/str(seed)/name
            if old['input_sha256'].get(str(path)) != base.sha(path):
                raise ValueError(f'fixture identity differs: {path}')
            paths.append(path)
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        for path in sorted((ROOT/crate/'src').rglob('*.rs')):
            if first['input_sha256'].get(str(path)) != base.sha(path):
                raise ValueError(f'first reference source differs: {path}')
            paths.append(path)
    pins = {str(path): base.sha(path) for path in paths}
    report = {'schema_version': 1, 'kind': 'popc-baseline-cutoff-pressure', 'status': 'incomplete',
              'input_sha256': pins, 'openmm_version': mm.version.version,
              'strains': STRAINS, 'limits': {'wall_seconds_per_calculation': 120, 'address_space_bytes': 2*1024**3},
              'cases': [], 'failure': None,
              'limitations': 'Post-hoc cutoff correction on three related cropped states; no ensemble, independent conversion, GPU or membrane validation.'}
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    bounded.TIMEOUT = 120
    try:
        with tempfile.TemporaryDirectory(prefix='gumol-popc-cutoff-corrected-') as name:
            directory = Path(name)
            for seed in SEEDS:
                case = {'seed': seed, 'axes': [], 'failure': None}
                report['cases'].append(case)
                try:
                    top = previous.ARCHIVE/str(seed)/'popc-smoke.prmtop'
                    crd = previous.ARCHIVE/str(seed)/'popc-smoke.inpcrd'
                    state, err = directory/f'{seed}-state.json', directory/f'{seed}-state.err'
                    run = bounded.bounded([str(reference.BINARY), str(top), str(crd)], state, err, env)
                    case['gumol_run'] = run
                    case['gumol_stderr'] = err.read_text(errors='replace')[-4000:]
                    if run['exit_code'] != 0 or run['timed_out']:
                        raise ValueError('Gumol calculation failed or timed out')
                    data = json.loads(state.read_text())
                    case['gumol_pressure_bar'] = data['pressure_bar']
                    for axis in range(3):
                        output, err = directory/f'{seed}-axis{axis}.json', directory/f'{seed}-axis{axis}.err'
                        cmd = [sys.executable, str(Path(__file__).resolve()), '--worker', '--axis', str(axis), '--top', str(top), '--state', str(state)]
                        axis_run = bounded.bounded(cmd, output, err, env)
                        item = {'axis': axis, 'run': axis_run}
                        case['axes'].append(item)
                        if axis_run['exit_code'] != 0 or axis_run['timed_out']:
                            raise ValueError(f'axis {axis} reference failed: {err.read_text(errors="replace")[-2000:]}')
                        result = json.loads(output.read_text())
                        coarse, fine = [estimate['pressure_bar'] for estimate in result['estimates']]
                        conv_error, conv_limit = abs(coarse-fine), .05+5e-5*abs(fine)
                        error, limit = abs(data['pressure_bar'][axis]-fine), .1+1e-4*abs(fine)
                        item.update(result=result, convergence_error_bar=conv_error,
                                    convergence_limit_bar=conv_limit, pressure_error_bar=error,
                                    pressure_limit_bar=limit,
                                    passed=bool(conv_error <= conv_limit and error <= limit))
                        if seed == 13061:
                            prior_fine = first['axes'][axis]['result']['estimates'][1]['pressure_bar']
                            item['prior_reference_error_bar'] = abs(fine-prior_fine)
                            item['prior_reference_limit_bar'] = .1+1e-4*abs(prior_fine)
                            item['passed'] = bool(item['passed'] and item['prior_reference_error_bar'] <= item['prior_reference_limit_bar'])
                        print(json.dumps({'seed': seed, 'axis': axis, 'passed': item['passed'],
                            'error_bar': error, 'convergence_error_bar': conv_error,
                            'crossing_counts': [e['cutoff_correction']['count'] for e in result['estimates']]}), flush=True)
                    all_estimates = [e for a in case['axes'] for e in a['result']['estimates']]
                    case['crossing_control_passed'] = bool(any(e['cutoff_correction']['count'] for e in all_estimates)
                        and any(abs(e['pressure_bar']-e['raw_pressure_bar']) > .01 for e in all_estimates))
                    case['passed'] = bool(len(case['axes']) == 3 and all(a['passed'] for a in case['axes']) and case['crossing_control_passed'])
                except Exception as exc:
                    case['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
                    case['passed'] = False
                    print(json.dumps({'seed': seed, 'failure': case['failure']}), flush=True)
        if any(base.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('input changed during comparison')
        report['status'] = 'passed' if len(report['cases']) == 3 and all(c['passed'] for c in report['cases']) else 'failed'
    except Exception as exc:
        report['status'] = 'failed'
        report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
