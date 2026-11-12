#!/usr/bin/env python3
"""Measure one GROMACS-only sensitivity control against the completed pilot."""
import argparse
import json
from pathlib import Path
import re

import numpy as np
import phase2
from phase2_compare_popc_short_dynamics import DATA, GMX, HISTORY, LIBRARY, SOURCE_TOPOLOGY, g96_velocities, run, write_g96
from phase2_popc_continuation import series
from phase2_popc_pilot_divergence import summary
from phase2_popc_reference_geometry_audit import frame

ROOT = phase2.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE/'published-popc-sensitivity-control-v1.json'
CASE = DATA/'same-state-pilot-1000step-acquisition-v1'
DIAGNOSTIC = DATA/'same-state-pilot-divergence-v1/manifest.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    old_manifest = CASE/'manifest.json'
    if (phase2.sha(old_manifest) != protocol['original_acquisition_manifest_sha256']
            or phase2.sha(DIAGNOSTIC) != protocol['divergence_diagnostic_sha256']):
        raise ValueError('original results differ')
    prior = phase2.load_json(old_manifest.read_text())
    if prior['status'] != 'continuation_screens_unresolved':
        raise ValueError('original trajectory outcome differs')
    gmx_dir = CASE/'gromacs'
    initial, mdp = gmx_dir/'initial.g96', gmx_dir/'settings.mdp'
    qpath, vpath = gmx_dir/'positions.xvg', gmx_dir/'velocities.xvg'
    for path in (initial, mdp, qpath, vpath):
        if phase2.sha(path) != prior['output_sha256'][str(path.relative_to(CASE))]:
            raise ValueError(f'original GROMACS output differs: {path}')
    for path in (SOURCE_TOPOLOGY, GMX, LIBRARY.resolve(), HISTORY):
        if phase2.sha(path) != prior['input_sha256'][str(path)]:
            raise ValueError(f'original input differs: {path}')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope']}
    try:
        pins = phase2.snapshot_sources([Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                ROOT/'scripts/phase2_compare_popc_short_dynamics.py',
                ROOT/'scripts/phase2_popc_continuation.py', ROOT/'scripts/phase2_popc_pilot_divergence.py',
                PROTOCOL, old_manifest, DIAGNOSTIC, initial, mdp, SOURCE_TOPOLOGY, GMX,
                LIBRARY.resolve(), HISTORY], output)
        report['input_sha256'] = {**pins, str(qpath): phase2.sha(qpath), str(vpath): phase2.sha(vpath)}
        q, _, box = frame(initial)
        v = g96_velocities(initial)
        magnitude = protocol['perturbation']['maximum_absolute_nm_ps']
        rng = np.random.default_rng(protocol['perturbation']['seed'])
        altered = v + rng.uniform(-magnitude, magnitude, v.shape)
        destination = output/'initial.g96'
        write_g96(initial, q, altered, box, destination)
        qr, _, br = frame(destination)
        vr = g96_velocities(destination)
        if (np.max(np.abs(qr-q)) > 1e-9 or np.max(np.abs(br-box)) > 1e-9
                or np.max(np.abs(vr-altered)) > 1e-9
                or np.max(np.abs(vr-v)) > magnitude + 1e-9):
            raise ValueError('perturbed G96 input differs from frozen plan')
        (output/'settings.mdp').write_bytes(mdp.read_bytes())
        (output/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
        run([GMX, 'grompp', '-f', 'settings.mdp', '-c', destination, '-p', SOURCE_TOPOLOGY,
             '-o', 'run.tpr', '-po', 'processed.mdp', '-pp', 'processed.top', '-maxwarn', '1'],
            output, 'grompp', protocol)
        warning = (output/'grompp.stderr').read_text()
        if (len(re.findall(r'^WARNING\s+\d+\s+\[', warning, re.MULTILINE)) != 1
                or 'You are not using center of mass motion removal' not in warning):
            raise ValueError('unexpected GROMACS warning')
        run([GMX, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-ntmpi', '1', '-ntomp', '1',
             '-nb', 'cpu', '-noconfout'], output, 'mdrun', protocol)
        run([GMX, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-ox', 'positions.xvg',
             '-ov', 'velocities.xvg', '-xvg', 'none', '-fp'], output, 'traj', protocol, '0\n')
        q0 = series(qpath, protocol['steps'], protocol['sample_stride_steps'])
        v0 = series(vpath, protocol['steps'], protocol['sample_stride_steps'])
        q1 = series(output/'positions.xvg', protocol['steps'], protocol['sample_stride_steps'])
        v1 = series(output/'velocities.xvg', protocol['steps'], protocol['sample_stride_steps'])
        initial_velocity_error = float(np.max(np.abs(v1[0]-v0[0])))
        if initial_velocity_error > protocol['initial_saved_velocity_max_difference_nm_ps']:
            raise ValueError('saved initial velocity perturbation exceeds frozen limit')
        lines = initial.read_text().splitlines()
        start, end = lines.index('POSITION')+1, lines.index('END', lines.index('POSITION')+1)
        names = np.asarray([line.split()[1] for line in lines[start:end]])
        if names.shape != (32512,) or set(names) != {'PA', 'PC', 'OL', 'WAT'}:
            raise ValueError('invalid atom identities')
        water = names == 'WAT'
        with HISTORY.open() as stream:
            targets = np.asarray(phase2.load_json(next(stream))['targets'])
        if targets.shape != (25856, 3):
            raise ValueError('unexpected constraint targets')
        pairs, lengths = targets[:, :2].astype(int), targets[:, 2]/10
        geometry = []
        for positions in q1:
            delta = positions[pairs[:, 0]]-positions[pairs[:, 1]]
            delta -= box*np.rint(delta/box)
            geometry.append(float(np.max(np.abs(np.linalg.norm(delta, axis=1)/lengths-1))))
        prior_diagnostic = phase2.load_json(DIAGNOSTIC.read_text())
        rows = []
        for step in protocol['comparison_steps']:
            idx = step//protocol['sample_stride_steps']
            delta = q1[idx]-q0[idx]
            delta -= box*np.rint(delta/box)
            pos = np.linalg.norm(delta, axis=1)
            vel = np.linalg.norm(v1[idx]-v0[idx], axis=1)
            old = next(x for x in prior_diagnostic['checkpoints'] if x['step'] == step)
            rows.append({'step': step, 'same_engine_all_position_nm': summary(pos),
                         'same_engine_water_position_nm': summary(pos[water]),
                         'same_engine_all_velocity_nm_ps': summary(vel),
                         'same_engine_water_velocity_nm_ps': summary(vel[water]),
                         'cross_engine_all_position_nm': old['groups']['all']['position_nm'],
                         'cross_engine_water_position_nm': old['groups']['WAT']['position_nm']})
        report['initial_saved_velocity_max_difference_nm_ps'] = initial_velocity_error
        report['gromacs_sampled_geometry'] = {'frames': len(geometry), 'maximum_relative_error': max(geometry)}
        report['checkpoints'] = rows
        if any(phase2.sha(path) != digest for path, digest in report['input_sha256'].items()):
            raise ValueError('sensitivity input changed')
        report['status'] = ('sensitivity_control_completed' if max(geometry) <= protocol['constraint_relative_limit']
                            else 'sensitivity_control_geometry_unresolved')
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure'),
                      'initial_saved_velocity_max_difference_nm_ps': report.get('initial_saved_velocity_max_difference_nm_ps'),
                      'gromacs_sampled_geometry': report.get('gromacs_sampled_geometry'),
                      'checkpoints': report.get('checkpoints')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
