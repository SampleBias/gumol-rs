#!/usr/bin/env python3
"""Independently check a completed native checkpoint while a pilot is running."""
import argparse
import json
from pathlib import Path

import numpy as np
import phase2
from phase2_compare_popc_short_dynamics import DATA, GMX, LIBRARY, SOURCE_TOPOLOGY, comparison, write_g96
from phase2_compare_popc_source_gromacs import MDP, run
from phase2_popc_continuation import NATIVE
from phase2_popc_reference_geometry_audit import frame

ROOT = phase2.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE/'published-popc-same-state-pilot-protocol-v1.json'
STATIC = GATE/'published-popc-gromacs-force-protocol-v1.json'
ACQUISITION = DATA/'same-state-pilot-1000step-acquisition-v1'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--step', type=int, choices=[0, 100, 500, 1000], required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    protocol, static = (phase2.load_json(p.read_text()) for p in (PROTOCOL, STATIC))
    if (protocol['force_limits'] != static['force_limits']
            or protocol['mesh_convergence_limits'] != static['mesh_convergence_limits']):
        raise ValueError('previous static limits differ')
    for path, key in ((SOURCE_TOPOLOGY, 'source_topology_sha256'),
                      (GMX, 'gromacs_binary_sha256'), (LIBRARY, 'gromacs_library_sha256')):
        if phase2.sha(path) != static[key]:
            raise ValueError(f'reference input differs: {path}')
    decision = DATA/'same-state-pilot-capacity-v1/manifest.json'
    for path in (PROTOCOL, NATIVE, decision):
        digest = phase2.sha(path)
        archived = ACQUISITION/'sources'/digest/path.name
        if not archived.is_file() or phase2.sha(archived) != digest:
            raise ValueError(f'acquisition source snapshot differs: {path}')
    native = ACQUISITION/f'native/state-{args.step}.json'
    state = phase2.load_json(native.read_text())
    if state['step'] != args.step:
        raise ValueError('checkpoint step differs')
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'step': args.step,
              'scope': 'Preliminary same-state checkpoint; acquisition is not yet independently completed.'}
    try:
        original = DATA/'frame-100000ps.g96'
        pins = phase2.snapshot_sources([Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                ROOT/'scripts/phase2_compare_popc_short_dynamics.py',
                ROOT/'scripts/phase2_compare_popc_source_gromacs.py',
                PROTOCOL, STATIC, original, native, SOURCE_TOPOLOGY, GMX, LIBRARY.resolve(),
                NATIVE, decision], output)
        report['input_sha256'] = pins
        q, v, force, box = (np.asarray(state[k], dtype=float) for k in
                            ('positions_nm', 'velocities_nm_ps', 'forces_kj_mol_nm', 'box_nm'))
        if (q.shape != (32512, 3) or v.shape != q.shape or force.shape != q.shape
                or box.shape != (3,) or not all(np.isfinite(x).all() for x in (q, v, force, box))):
            raise ValueError('invalid checkpoint')
        handoff = output/'native.g96'
        write_g96(original, q, v, box, handoff)
        qr, _, br = frame(handoff)
        if np.max(np.abs(qr-q)) > 1e-9 or np.max(np.abs(br-box)) > 1e-9:
            raise ValueError('native coordinate handoff differs')
        refs = {}
        for label, spacing in (('coarse', '0.03'), ('fine', '0.025')):
            d = output/label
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
                raise ValueError('invalid static reference forces')
            refs[label] = values[1:].reshape(32512, 3)
        fl, ml = protocol['force_limits'], protocol['mesh_convergence_limits']
        report['same_state_force'] = comparison(force, refs['fine'], fl['absolute_kj_mol_nm'], fl['relative'])
        report['reference_mesh_convergence'] = comparison(refs['coarse'], refs['fine'],
                                                           ml['absolute_kj_mol_nm'], ml['relative'])
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('checkpoint input changed')
        passed = (report['same_state_force']['components_above_limit'] == 0
                  and report['reference_mesh_convergence']['components_above_limit'] == 0)
        report['status'] = 'checkpoint_screens_passed' if passed else 'checkpoint_screens_unresolved'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'step',
                         'same_state_force', 'reference_mesh_convergence')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
