#!/usr/bin/env python3
"""Evaluate the failed continuation's native state with original-topology GROMACS."""
import argparse
import json
from pathlib import Path

import numpy as np
import phase2
from phase2_compare_popc_short_dynamics import DATA, GMX, LIBRARY, SOURCE_TOPOLOGY, comparison, write_g96
from phase2_compare_popc_source_gromacs import MDP, run
from phase2_popc_continuation import series
from phase2_popc_reference_geometry_audit import frame

ROOT = phase2.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE/'published-popc-continuation-force-diagnostic-v1.json'
BASE = GATE/'published-popc-gromacs-force-protocol-v1.json'
CASE = DATA/'continuation-100-step-100ns-recovery-v1'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    base = phase2.load_json(BASE.read_text())
    manifest = CASE/'manifest.json'
    if phase2.sha(manifest) != protocol['continuation_manifest_sha256']:
        raise ValueError('continuation manifest differs')
    previous = phase2.load_json(manifest.read_text())
    if previous['status'] != 'continuation_screens_unresolved':
        raise ValueError('expected retained unresolved trajectory comparison')
    for path, key in ((SOURCE_TOPOLOGY, 'source_topology_sha256'),
                      (GMX, 'gromacs_binary_sha256'), (LIBRARY, 'gromacs_library_sha256')):
        if phase2.sha(path) != base[key]:
            raise ValueError(f'original reference input differs: {path}')
    native = CASE/'native/state-100.json'
    reference = CASE/'gromacs/forces.xvg'
    for path in (native, reference):
        if phase2.sha(path) != previous['output_sha256'][str(path.relative_to(CASE))]:
            raise ValueError(f'continuation output differs: {path}')
    if (protocol['force_limits'] != base['force_limits']
            or protocol['mesh_limits'] != base['mesh_convergence_limits']):
        raise ValueError('force or mesh thresholds differ from previous static checks')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope']}
    try:
        original = DATA/'frame-100000ps.g96'
        pins = phase2.snapshot_sources([Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                 ROOT/'scripts/phase2_compare_popc_short_dynamics.py',
                 ROOT/'scripts/phase2_compare_popc_source_gromacs.py',
                 ROOT/'scripts/phase2_popc_continuation.py', PROTOCOL, BASE, manifest,
                 native, reference, original, SOURCE_TOPOLOGY, GMX, LIBRARY.resolve()], output)
        report['input_sha256'] = pins
        state = phase2.load_json(native.read_text())
        q, v, f, box = (np.asarray(state[k], dtype=float) for k in
                        ('positions_nm', 'velocities_nm_ps', 'forces_kj_mol_nm', 'box_nm'))
        handoff = output/'native-step-100.g96'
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
                d, 'grompp', protocol)
            run([GMX, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-ntmpi', '1', '-ntomp', '1',
                 '-nb', 'cpu', '-noconfout'], d, 'mdrun', protocol)
            run([GMX, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-of', 'forces.xvg',
                 '-xvg', 'none', '-fp'], d, 'traj', protocol, '0\n')
            values = np.loadtxt(d/'forces.xvg')
            if values.shape != (1+3*32512,) or not np.isfinite(values).all():
                raise ValueError('invalid static reference forces')
            refs[label] = values[1:].reshape(32512, 3)
        coarse, fine = refs['coarse'], refs['fine']
        initial_reference = series(reference, 100, 10)[-1]
        limits, mesh_limits = protocol['force_limits'], protocol['mesh_limits']
        report['native_vs_gromacs_on_native_state'] = comparison(
            f, fine, limits['absolute_kj_mol_nm'], limits['relative'])
        report['gromacs_mesh_convergence'] = comparison(
            coarse, fine, mesh_limits['absolute_kj_mol_nm'], mesh_limits['relative'])
        report['gromacs_native_vs_gromacs_trajectory_coordinates'] = comparison(
            fine, initial_reference, limits['absolute_kj_mol_nm'], limits['relative'])
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('diagnostic input changed')
        passed = (report['native_vs_gromacs_on_native_state']['components_above_limit'] == 0
                  and report['gromacs_mesh_convergence']['components_above_limit'] == 0)
        report['status'] = 'same_state_diagnostic_passed' if passed else 'same_state_diagnostic_unresolved'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({key: report.get(key) for key in ('status', 'failure',
          'native_vs_gromacs_on_native_state', 'gromacs_mesh_convergence',
          'gromacs_native_vs_gromacs_trajectory_coordinates')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
