#!/usr/bin/env python3
"""Check short membrane pressure trials against independent conditional references."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import phase2
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run

PROTOCOL = GATE/'fresh-membrane-pressure-control-v1.json'
PRESSURE_PROTOCOL = GATE/'fresh-membrane-pressure-protocol-v1.json'
REFERENCE = GATE/'membrane-trial-reference-protocol-v1.json'
MESH = GATE/'membrane-trial-reference-mesh-followup-v1.json'
PRESSURE = RECOVERY/'fresh-membrane-pressure-v1'
BINARY = ROOT/'target/release/examples/phase2_fresh_membrane_trials'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol, baseline, mesh = (phase2.load_json(x.read_text()) for x in (PROTOCOL, REFERENCE, MESH))
    if protocol['reference_grids'] != mesh['reference_grids']:
        raise ValueError('reference grids differ from accepted follow-up')
    limits = protocol['criteria']
    old_limits = baseline['criteria']
    expected = {
        'force_absolute_kj_mol_nm': old_limits['native_force']['absolute'],
        'force_relative': old_limits['native_force']['relative'],
        'energy_absolute_kj_mol': old_limits['energy_change']['absolute'],
        'energy_relative': old_limits['energy_change']['relative'],
        'cost_absolute': old_limits['dimensionless_cost'],
        'mesh_force_absolute_kj_mol_nm': old_limits['reference_force']['absolute'],
        'mesh_force_relative': old_limits['reference_force']['relative'],
        'mesh_energy_absolute_kj_mol': old_limits['reference_energy_change']['absolute'],
        'mesh_energy_relative': old_limits['reference_energy_change']['relative'],
        'constraint_relative': old_limits['geometry'],
    }
    if limits != expected:
        raise ValueError('control numerical limits differ from original trial protocol')
    prior = phase2.load_json((PRESSURE/'manifest.json').read_text())
    if (prior['status'] != 'fresh_saved_state_pressure_checks_passed'
            or prior['input_sha256'].get(str(PRESSURE_PROTOCOL)) != phase2.sha(PRESSURE_PROTOCOL)
            or sorted(x['kind'] for x in prior['cases'] if x['passed']) != ['popc', 'walp']):
        raise ValueError('fresh saved-state pressure prerequisite did not pass')
    frames = {'popc': PRESSURE/'popc-pressure-input.json', 'walp': PRESSURE/'walp-fresh/state-2010.json'}
    for path in frames.values():
        if phase2.sha(path) != prior['output_sha256'][str(path.relative_to(PRESSURE))]:
            raise ValueError(f'pressure input frame changed: {path}')
    tops = {'popc': BASE/'full-popc-source/popc-pairs-normalized.prmtop',
            'walp': BASE/'walp-assembly-1/walp23-popc.prmtop'}
    coords = {'popc': POPC/'reconstructed-v1/100000/frame.inpcrd',
              'walp': BASE/'walp-refine-5/stage-2.inpcrd'}
    for path in (*tops.values(), *coords.values()):
        if prior['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'pressure control ingredient changed: {path}')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'], 'cases': []}
    try:
        from openmm import app
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                 ROOT/'scripts/phase2_fresh_membrane_pressure.py',
                 ROOT/'scripts/phase2_membrane_reference.py', ROOT/'scripts/phase2_geometry.py',
                 ROOT/'examples/phase2_fresh_membrane_trials.rs',
                 ROOT/'gumol-sim/src/md/monte_carlo_barostat.rs',
                 ROOT/'gumol-sim/src/md/molecular_scaling.rs', ROOT/'Cargo.lock',
                 PROTOCOL, PRESSURE_PROTOCOL, REFERENCE, MESH, BINARY, PRESSURE/'manifest.json',
                 *frames.values(), *tops.values(), *coords.values(),
                 BASE/'walp-assembly-1/mapping.json',
                 ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb',
                 Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml']
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
        pins = phase2.snapshot_sources(list(dict.fromkeys(files)), output)
        report['input_sha256'] = pins
        limits = protocol['criteria']
        resources = protocol['resources']
        for kind, step in (('popc', 1000), ('walp', 2010)):
            directory = output/kind
            directory.mkdir()
            native = directory/'native'
            run([BINARY, tops[kind], coords[kind], frames[kind], str(step), native], native,
                resources['wall_limit_seconds_per_native'], resources['address_limit_bytes'], parse_json=False)
            capture = phase2.load_json((native/'capture.json').read_text())
            if (capture['completed_steps'] != protocol['settings']['steps'] or len(capture['trials']) != 8
                    or [x['step'] for x in capture['trials']] != list(range(1, 9))):
                raise ValueError('incomplete trial capture')
            geometry = phase2.verify_history(native/'constraints.jsonl', 8)
            refs = {}
            for level in ('coarse', 'fine'):
                ref_dir = directory/level
                refs[level] = run([sys.executable, ROOT/'scripts/phase2_membrane_reference.py',
                                   '--kind', kind, '--output', ref_dir, '--worker', level,
                                   '--reference-mesh-followup'], ref_dir,
                                  resources['wall_limit_seconds_per_reference'], resources['address_limit_bytes'])
            checks = refs['fine']['checks']
            if len(checks) != 8 or len(refs['coarse']['checks']) != 8:
                raise ValueError('incomplete reference checks')
            convergence = []
            for coarse, fine in zip(refs['coarse']['checks'], checks):
                if coarse['step'] != fine['step']:
                    raise ValueError('reference step order differs')
                cf = np.load(directory/'coarse'/f"force-{coarse['step']}.npz")['forces']
                ff = np.load(directory/'fine'/f"force-{fine['step']}.npz")['forces']
                failures = int(np.sum(np.abs(cf-ff) > limits['mesh_force_absolute_kj_mol_nm']
                                      + limits['mesh_force_relative']*np.abs(ff)))
                energy_error = abs(coarse['energy_change']-fine['energy_change'])
                energy_limit = limits['mesh_energy_absolute_kj_mol']+limits['mesh_energy_relative']*abs(fine['energy_change'])
                convergence.append({'step': fine['step'], 'force_failures': failures,
                                    'energy_change_error': energy_error, 'energy_change_limit': energy_limit})
            numeric = all(c['force_failures'] == 0 and c['energy_change_error'] <= c['energy_change_limit']
                          and c['cost_error'] <= limits['cost_absolute'] and c['decision_matches'] for c in checks)
            numeric = numeric and all(c['force_failures'] == 0 and c['energy_change_error'] <= c['energy_change_limit']
                                      for c in convergence)
            coverage = 0 < refs['fine']['accepted'] < 8 and refs['fine']['proposal_axes'] == ['lateral', 'normal']
            case = {'kind': kind, 'geometry': geometry, 'reference': refs['fine'],
                    'reference_convergence': convergence, 'numerical_checks_passed': numeric,
                    'coverage_passed': coverage, 'passed': numeric and coverage}
            report['cases'].append(case)
            phase2.write_json(directory/'result.json', case)
            print(json.dumps({'kind': kind, 'numerical_checks_passed': numeric, 'coverage_passed': coverage,
                              'accepted': refs['fine']['accepted'], 'proposal_axes': refs['fine']['proposal_axes']}), flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('control input changed')
        report['status'] = 'conditional_pressure_control_checks_passed' if all(c['passed'] for c in report['cases']) else 'conditional_pressure_control_checks_unresolved'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
