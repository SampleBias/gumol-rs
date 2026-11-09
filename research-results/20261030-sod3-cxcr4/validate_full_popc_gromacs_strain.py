#!/usr/bin/env python3
"""Independent original-topology finite-strain check of full POPC pressure."""
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np
from openmm import app, unit

import audit_popc_molecular_strain as imaging
import validate_ewald_lj_baseline_correction as correction
import validate_popc_source_gromacs as base

ROOT, GATE = base.ROOT, base.GATE
STATE = ROOT/'dev_archive/generated/full-popc-gpu-pressure-water-followup-20261109/stdout.json'
PREVIOUS = GATE/'full-popc-gromacs-periodic-pressure-20261109.json'
PROTOCOL = GATE/'FULL_POPC_STRAIN_G96_SPACING_FOLLOWUP.md'
FIRST = GATE/'full-popc-gromacs-strain-20261109.json'
PRECISION_FAILURE = GATE/'full-popc-gromacs-strain-precision-followup-20261109.json'
TEMPLATE = ROOT/'dev_archive/generated/full-popc-gromacs-periodic-pressure-20261109/state.g96'
OUT = ROOT/'dev_archive/generated/full-popc-gromacs-strain-g96-spacing-20261109'
REPORT = GATE/'full-popc-gromacs-strain-g96-spacing-20261109.json'
STRAINS = (1e-5, 5e-6)
AXIS = 2
BAR = 16.60538783


def state_geometry():
    state = json.loads(STATE.read_text())
    q = np.asarray(state['positions_nm'], dtype=float)
    box = np.asarray(state['initial_cell_nm'], dtype=float)
    if q.shape != (32512, 3) or box.shape != (3,) or not np.isfinite(q).all() or np.min(box) <= 2:
        raise ValueError('invalid state positions or box')
    top = app.AmberPrmtopFile(str(base.AMBER))
    whole, centers, _ = imaging.molecule_images(top.topology, q, box, state['molecules'])
    return top, whole, centers, box


def endpoint(whole, centers, box, strain, sign):
    xyz = whole.copy()
    xyz[:, AXIS] += sign*strain*centers[:, AXIS]
    cell = box.copy()
    cell[AXIS] *= 1+sign*strain
    return np.round(xyz, 12), np.round(cell, 12)


def read_double_trr(path, expected_atoms):
    """Read the one-frame, double-precision TRR emitted by this protocol."""
    with path.open('rb') as file:
        def integer():
            raw = file.read(4)
            if len(raw) != 4:
                raise ValueError('truncated TRR integer')
            return struct.unpack('>i', raw)[0]
        if integer() != 1993 or integer() != 13 or integer() != 12 or file.read(12) != b'GMX_trn_file':
            raise ValueError('unsupported TRR header')
        sizes = [integer() for _ in range(10)]
        atoms, step, nre = integer(), integer(), integer()
        if (atoms != expected_atoms or step != 0 or nre != 0 or sizes[:2] != [0, 0] or
                sizes[2:7] != [72, 0, 0, 0, 0] or sizes[7] != 24*atoms or sizes[8] != 0 or sizes[9] != 24*atoms):
            raise ValueError(f'unsupported TRR block layout: {sizes}, atoms={atoms}')
        clock = file.read(16)
        if len(clock) != 16:
            raise ValueError('truncated TRR time')
        box_data = file.read(72)
        xyz_data = file.read(24*atoms)
        if len(box_data) != 72 or len(xyz_data) != 24*atoms:
            raise ValueError('truncated TRR coordinates')
        cell = np.frombuffer(box_data, dtype='>f8').astype(float).reshape((3, 3))
        xyz = np.frombuffer(xyz_data, dtype='>f8').astype(float).reshape((atoms, 3))
        if not np.isfinite(cell).all() or not np.isfinite(xyz).all():
            raise ValueError('nonfinite TRR coordinates or cell')
        return xyz, cell


def audit_cutoffs():
    top, whole, centers, box = state_geometry()
    system = top.createSystem(nonbondedMethod=app.NoCutoff, constraints=None,
                              rigidWater=False, removeCMMotion=False)
    nb = next(force for force in system.getForces() if force.__class__.__name__ == 'NonbondedForce')
    particles = [nb.getParticleParameters(i) for i in range(len(whole))]
    charges = np.asarray([x[0].value_in_unit(unit.elementary_charge) for x in particles])
    sigmas = np.asarray([x[1].value_in_unit(unit.nanometer) for x in particles])
    eps = np.asarray([x[2].value_in_unit(unit.kilojoule_per_mole) for x in particles])
    if (not np.isfinite(charges).all() or not np.isfinite(sigmas).all() or not np.isfinite(eps).all() or
            np.min(sigmas) < 0 or np.min(eps) < 0):
        raise ValueError('invalid particle parameters')
    exceptions = set()
    for i in range(nb.getNumExceptions()):
        a, b, *_ = nb.getExceptionParameters(i)
        exceptions.add(tuple(sorted((int(a), int(b)))))
    # GROMACS uses erfc(beta * cutoff) = ewald-rtol.
    lo, hi = 0., 10.
    for _ in range(100):
        mid = (lo+hi)/2
        if math.erfc(mid) > 1e-9:
            lo = mid
        else:
            hi = mid
    beta = (lo+hi)/2
    def pair(r, i, j):
        sigma, epsilon = (sigmas[i]+sigmas[j])/2, math.sqrt(eps[i]*eps[j])
        s6 = (sigma/r)**6
        return 4*epsilon*(s6*s6-s6)+138.935456*charges[i]*charges[j]*math.erfc(beta*r)/r
    rounded_base = np.round(whole, 12)
    ends = {s: (endpoint(whole, centers, box, s, 1), endpoint(whole, centers, box, s, -1)) for s in STRAINS}
    pairs = {s: [] for s in STRAINS}
    for i in range(len(whole)-1):
        raw = rounded_base[i+1:]-rounded_base[i]
        lattice = np.rint(raw/box)
        distance = np.linalg.norm(raw-lattice*box, axis=1)
        center_delta = centers[i+1:]-centers[i]
        bound = STRAINS[0]*np.abs(center_delta[:, AXIS]-lattice[:, AXIS]*box[AXIS])+4e-12
        if np.max(bound) >= np.min(box)/2-1.-1e-8:
            raise ValueError('cutoff-neighbor bound is not valid')
        active = ((charges[i] != 0) & (charges[i+1:] != 0)) | ((eps[i] != 0) & (eps[i+1:] != 0))
        candidates = np.flatnonzero(active & (np.abs(distance-1.) <= bound))
        for offset in candidates:
            j = i+1+int(offset)
            if (i, j) in exceptions:
                continue
            baseline = float(distance[offset])
            if abs(baseline-1.) <= 1e-12:
                raise ValueError('ambiguous baseline cutoff membership')
            for strain in STRAINS:
                ds = []
                for xyz, cell in ends[strain]:
                    delta = xyz[j]-xyz[i]
                    delta -= cell*np.rint(delta/cell)
                    ds.append(float(np.linalg.norm(delta)))
                inside = baseline < 1.
                if inside == (ds[0] < 1.) and inside == (ds[1] < 1.):
                    continue
                adjust = correction.correct_difference(0., 0., inside, ds[0] < 1., ds[1] < 1.,
                                                       pair(ds[0], i, j), pair(ds[1], i, j))
                pairs[strain].append({'atoms': [i, j], 'baseline_nm': baseline, 'plus_nm': ds[0],
                                      'minus_nm': ds[1], 'difference_adjustment_kj_mol': float(adjust)})
    return {'beta_per_nm': beta, 'cases': [{'strain': s, 'count': len(pairs[s]), 'pairs': pairs[s],
            'difference_adjustment_kj_mol': math.fsum(x['difference_adjustment_kj_mol'] for x in pairs[s])}
            for s in STRAINS]}


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite an earlier attempt')
    previous = json.loads(PREVIOUS.read_text())
    if (previous['status'] != 'passed' or json.loads(FIRST.read_text())['status'] != 'failed' or
            json.loads(PRECISION_FAILURE.read_text())['status'] != 'failed'):
        raise ValueError('matched-state virial comparison has not passed')
    for path in (STATE, base.TOP, base.GRO, base.AMBER, base.GMX):
        if base.sha(path) != previous['input_sha256'][str(path)]:
            raise ValueError(f'prior input changed: {path}')
    OUT.mkdir(parents=True)
    files = [Path(__file__).resolve(), Path(imaging.__file__).resolve(), Path(correction.__file__).resolve(),
             PROTOCOL, FIRST, PRECISION_FAILURE, GATE/'FULL_POPC_STRAIN_PRECISION_FOLLOWUP.md',
             GATE/'FULL_POPC_GROMACS_STRAIN_PROTOCOL.md', PREVIOUS, TEMPLATE,
             STATE, base.AMBER, base.TOP, base.GRO, base.GMX,
             base.GMXDIR/'libgromacs_d.so.9.0.0']
    pins = {str(p): base.sha(p) for p in files}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins, 'cases': []}
    try:
        top, whole, centers, box = state_geometry()
        del top
        lines = TEMPLATE.read_text().splitlines()
        start, stop = lines.index('POSITION')+1, lines.index('END', lines.index('POSITION')+1)
        if stop-start != len(whole):
            raise ValueError('incorrect G96 template atom count')
        def run(command, directory, label, answer=None):
            info = base.run(command, directory, label, answer)
            if info['exit_code'] != 0 or info['timed_out']:
                raise ValueError(f'{directory.name}/{label} failed: {(directory/f"{label}.stderr").read_text(errors="replace")[-1500:]}')
            return info
        for strain in STRAINS:
            case = {'strain': strain, 'endpoints': []}
            report['cases'].append(case)
            for sign in (1, -1):
                xyz, cell = endpoint(whole, centers, box, strain, sign)
                directory = OUT/f'{strain:g}-{sign:+d}'
                directory.mkdir()
                coord_lines = [''.join(f'{float(x):18.12f}' for x in row) for row in xyz]
                if any(len(row) != 54 for row in coord_lines):
                    raise ValueError('G96 coordinates exceed fixed-width representation')
                output = ['TITLE', 'Full POPC molecular strain', 'END', 'POSITION']
                output.extend(lines[start+i][:24]+coord_lines[i] for i in range(len(xyz)))
                output.extend(['END', 'BOX', ''.join(f'{float(x):18.12f}' for x in cell), 'END'])
                (directory/'strain.g96').write_text('\n'.join(output)+'\n')
                (directory/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
                (directory/'settings.mdp').write_text(base.MDP.format(spacing='0.025'))
                commands = [
                    ('grompp', [base.GMX, 'grompp', '-f', 'settings.mdp', '-c', 'strain.g96', '-p', base.TOP,
                                '-o', 'run.tpr', '-po', 'processed.mdp', '-pp', 'processed.top', '-maxwarn', '0'], None),
                    ('mdrun', [base.GMX, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-ntmpi', '1', '-ntomp', '1', '-nb', 'cpu', '-noconfout'], None),
                    ('positions', [base.GMX, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-ox', 'positions.xvg', '-xvg', 'none', '-fp'], '0\n'),
                    ('energy', [base.GMX, 'energy', '-f', 'run.edr', '-o', 'energy.xvg', '-xvg', 'none', '-dp'], 'Potential\n0\n')]
                runs = [run(command, directory, label, answer) for label, command, answer in commands]
                values = np.loadtxt(directory/'positions.xvg')
                energy = np.loadtxt(directory/'energy.xvg')
                if values.shape != (1+3*len(xyz),) or energy.shape != (2,) or not np.isfinite(values).all() or not np.isfinite(energy).all():
                    raise ValueError('invalid GROMACS output')
                trr_xyz, trr_cell = read_double_trr(directory/'run.trr', len(xyz))
                if np.max(np.abs(trr_cell-np.diag(cell))) > 2e-12:
                    raise ValueError('double-precision TRR cell differs')
                delta = trr_xyz-xyz
                delta -= cell*np.rint(delta/cell)
                max_error = float(np.max(np.abs(delta)))
                if max_error > 2e-12:
                    raise ValueError('strained coordinate read-back differs')
                case['endpoints'].append({'sign': sign, 'cell_nm': cell.tolist(), 'volume_nm3': float(np.prod(cell)),
                    'energy_kj_mol': float(energy[1]), 'max_readback_error_nm': max_error, 'runs': runs,
                    'input_sha256': base.sha(directory/'strain.g96'), 'energy_sha256': base.sha(directory/'energy.xvg')})
        run_info = run([sys.executable, str(Path(__file__).resolve()), 'audit'], OUT, 'cutoff-audit')
        cutoff = json.loads((OUT/'cutoff-audit.stdout').read_text())
        report['cutoff_audit'] = {'run': run_info, **cutoff}
        kinetic = previous['state']['kinetic_kj_mol'][AXIS]
        volume = previous['state']['volume_nm3']
        target = previous['meshes']['fine']['reference_pressure_bar'][AXIS]
        for case, audited in zip(report['cases'], cutoff['cases']):
            plus, minus = case['endpoints']
            if case['strain'] != audited['strain'] or plus['sign'] != 1 or minus['sign'] != -1:
                raise ValueError('strain ordering differs')
            dv = plus['volume_nm3']-minus['volume_nm3']
            if dv <= 0:
                raise ValueError('invalid strained volume')
            difference = plus['energy_kj_mol']-minus['energy_kj_mol']
            case['raw_pressure_bar'] = (kinetic/volume-difference/dv)*BAR
            case['corrected_pressure_bar'] = (kinetic/volume-(difference+audited['difference_adjustment_kj_mol'])/dv)*BAR
            case['crossings'] = audited['count']
        coarse, fine = [case['corrected_pressure_bar'] for case in report['cases']]
        report['comparison'] = {'reference_virial_pressure_bar': target, 'fine_pressure_bar': fine,
            'pressure_error_bar': abs(fine-target), 'pressure_limit_bar': .25+1e-4*abs(target),
            'strain_difference_bar': abs(coarse-fine), 'strain_limit_bar': .1+1e-4*abs(fine)}
        if any(base.sha(p) != pins[str(p)] for p in files):
            raise ValueError('input changed during strain comparison')
        if (report['comparison']['pressure_error_bar'] > report['comparison']['pressure_limit_bar'] or
                report['comparison']['strain_difference_bar'] > report['comparison']['strain_limit_bar']):
            raise ValueError('strain convergence or virial agreement limit failed')
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'],
                      'comparison': report.get('comparison'),
                      'crossings': [c.get('crossings') for c in report['cases']]}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    if sys.argv[1:] == ['audit']:
        print(json.dumps(audit_cutoffs(), allow_nan=False))
    else:
        main()
