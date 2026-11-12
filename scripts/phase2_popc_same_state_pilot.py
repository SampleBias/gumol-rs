#!/usr/bin/env python3
"""Assess a 1 ps POPC pilot with original-topology same-coordinate forces."""
import argparse
import json
from pathlib import Path

import numpy as np
import phase2
from phase2_compare_popc_short_dynamics import DATA, GMX, LIBRARY, SOURCE_TOPOLOGY, comparison, write_g96
from phase2_compare_popc_source_gromacs import MDP, run
from phase2_popc_reference_geometry_audit import frame
from phase2_popc_reference_structure import circular_mean, split_leaflets

ROOT = phase2.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE/'published-popc-same-state-pilot-protocol-v1.json'
STATIC_PROTOCOL = GATE/'published-popc-gromacs-force-protocol-v1.json'
DEFAULT_ACQUISITION = DATA/'same-state-pilot-1000step-acquisition-v1'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--acquisition', type=Path, default=DEFAULT_ACQUISITION)
    args = parser.parse_args()
    acquisition, output = args.acquisition.resolve(), args.output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    static = phase2.load_json(STATIC_PROTOCOL.read_text())
    manifest = acquisition/'manifest.json'
    data = phase2.load_json(manifest.read_text())
    if (data['status'] not in ('continuation_screens_passed', 'continuation_screens_unresolved')
            or data['steps'] != protocol['steps'] or data['time_ps'] != protocol['frame_time_ps']
            or data['native_geometry']['status'] != 'passed'
            or data['native_geometry']['completed_steps'] != protocol['steps']
            or data['gromacs_sampled_geometry']['interval_steps'] != protocol['gromacs_geometry_stride_steps']):
        raise ValueError('incomplete or different trajectory acquisition')
    if (protocol['force_limits'] != static['force_limits']
            or protocol['mesh_convergence_limits'] != static['mesh_convergence_limits']):
        raise ValueError('same-state force or mesh limits differ from prior static criteria')
    for path, key in ((SOURCE_TOPOLOGY, 'source_topology_sha256'),
                      (GMX, 'gromacs_binary_sha256'), (LIBRARY, 'gromacs_library_sha256')):
        if phase2.sha(path) != static[key]:
            raise ValueError(f'original reference input differs: {path}')
    prior = DATA/'continuation-100-step-100ns-recovery-v1/manifest.json'
    diagnostic = DATA/'continuation-100-step-force-diagnostic-v1/manifest.json'
    if (phase2.sha(prior) != protocol['prior_100_step_manifest_sha256']
            or phase2.sha(diagnostic) != protocol['prior_same_state_diagnostic_sha256']):
        raise ValueError('prior recorded outcomes differ')
    states = [acquisition/f'native/state-{step}.json' for step in protocol['checkpoint_steps']]
    for path in states:
        if phase2.sha(path) != data['output_sha256'][str(path.relative_to(acquisition))]:
            raise ValueError(f'native checkpoint differs: {path}')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope']}
    try:
        original = DATA/'frame-100000ps.g96'
        pins = phase2.snapshot_sources([Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                ROOT/'scripts/phase2_compare_popc_short_dynamics.py',
                ROOT/'scripts/phase2_compare_popc_source_gromacs.py',
                ROOT/'scripts/phase2_popc_reference_structure.py', PROTOCOL, STATIC_PROTOCOL,
                manifest, prior, diagnostic, original, SOURCE_TOPOLOGY, GMX, LIBRARY.resolve(),
                *states], output)
        report['input_sha256'] = pins
        report['acquisition_manifest_sha256'] = phase2.sha(manifest)
        report['historical_separate_trajectory_screen'] = {
            'status': data['status'], 'checks': data['checks'],
            'note': 'Preserved separate-coordinate force screen; no force-model equivalence follows.'}
        report['native_geometry'] = data['native_geometry']
        report['gromacs_sampled_geometry'] = data['gromacs_sampled_geometry']
        lines = original.read_text().splitlines()
        start = lines.index('POSITION')+1
        end = lines.index('END', start)
        phosphorus = [i for i, line in enumerate(lines[start:end])
                      if line.split()[1:3] == ['PC', 'P31']]
        if len(phosphorus) != 128:
            raise ValueError('unexpected phosphorus selection')
        leaflets = None
        rows = []
        for step, native in zip(protocol['checkpoint_steps'], states):
            state = phase2.load_json(native.read_text())
            q, v, force, box = (np.asarray(state[k], dtype=float) for k in
                                ('positions_nm', 'velocities_nm_ps', 'forces_kj_mol_nm', 'box_nm'))
            if (q.shape != (32512, 3) or v.shape != q.shape or force.shape != q.shape
                    or box.shape != (3,) or not all(np.isfinite(x).all() for x in (q, v, force, box))):
                raise ValueError(f'invalid native phase space at step {step}')
            if leaflets is None:
                leaflets = split_leaflets(q[phosphorus, 2], box[2])
            z = q[phosphorus, 2]
            means = [circular_mean(z[group], box[2]) for group in leaflets]
            thickness = abs((means[1]-means[0]+box[2]/2) % box[2]-box[2]/2)
            case = output/f'step-{step}'
            case.mkdir()
            handoff = case/'native.g96'
            write_g96(original, q, v, box, handoff)
            qr, _, br = frame(handoff)
            if np.max(np.abs(qr-q)) > 1e-9 or np.max(np.abs(br-box)) > 1e-9:
                raise ValueError('native coordinate handoff differs')
            refs = {}
            for label, spacing in (('coarse', '0.03'), ('fine', '0.025')):
                d = case/label
                d.mkdir()
                (d/'settings.mdp').write_text(MDP.format(spacing=spacing))
                (d/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
                run([GMX, 'grompp', '-f', 'settings.mdp', '-c', handoff, '-p', SOURCE_TOPOLOGY,
                     '-o', 'run.tpr', '-po', 'processed.mdp', '-pp', 'processed.top', '-maxwarn', '0'],
                    d, 'grompp', static)
                run([GMX, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-ntmpi', '1', '-ntomp', '1',
                     '-nb', 'cpu', '-noconfout'], d, 'mdrun', static)
                run([GMX, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-of', 'forces.xvg',
                     '-xvg', 'none', '-fp'], d, 'traj', static, '0\n')
                values = np.loadtxt(d/'forces.xvg')
                if values.shape != (1+3*32512,) or not np.isfinite(values).all():
                    raise ValueError('invalid static reference force output')
                refs[label] = values[1:].reshape(32512, 3)
            fl, ml = protocol['force_limits'], protocol['mesh_convergence_limits']
            fc = comparison(force, refs['fine'], fl['absolute_kj_mol_nm'], fl['relative'])
            mesh = comparison(refs['coarse'], refs['fine'], ml['absolute_kj_mol_nm'], ml['relative'])
            trajectory = next(x for x in data['checks'] if x['step'] == step)
            row = {'step': step, 'same_state_force': fc, 'reference_mesh_convergence': mesh,
                   'trajectory_position_max_abs_nm': trajectory['position_max_abs_nm'],
                   'trajectory_velocity_max_abs_nm_ps': trajectory['velocity_max_abs_nm_ps'],
                   'historical_separate_trajectory_screen_passed': trajectory['passed'],
                   'exploratory_temperature_k': state['temperature_k'],
                   'exploratory_area_per_lipid_nm2_fixed_by_box': float(box[0]*box[1]/64),
                   'exploratory_phosphorus_plane_separation_nm': float(thickness)}
            row['same_state_checks_passed'] = fc['components_above_limit'] == 0 and mesh['components_above_limit'] == 0
            rows.append(row)
            print(json.dumps(row), flush=True)
        report['checkpoints'] = rows
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('pilot input changed during assessment')
        geometry_ok = (data['native_geometry']['maximum_relative_error'] <= protocol['constraint_relative_limit']
                       and data['gromacs_sampled_geometry']['maximum_relative_error'] <= protocol['constraint_relative_limit'])
        report['status'] = ('same_state_force_and_constraint_checks_passed'
                            if geometry_ok and all(x['same_state_checks_passed'] for x in rows)
                            else 'same_state_force_or_constraint_checks_unresolved')
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
