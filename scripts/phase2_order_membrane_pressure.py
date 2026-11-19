#!/usr/bin/env python3
"""Compare candidate membrane molecular pressure against independent references."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
import openmm
from openmm import app

import phase2
from phase2_fresh_membrane_pressure import BASE, GATE, POPC, RECOVERY, ROOT, run
from phase2_pressure_dispersion_followup import scaled_convention_difference

PROTOCOL = GATE/'CONSTRAINT_ORDER_MEMBRANE_PRESSURE_20261116.md'
FRESH_PROTOCOL = GATE/'fresh-membrane-pressure-protocol-v1.json'
REFERENCE = GATE/'recovery-membrane-pressure-protocol-v1.json'
FRESH = RECOVERY/'fresh-membrane-pressure-v1'
NATIVE = RECOVERY/'matched-membrane-native-v1'
AUDIT = RECOVERY/'pressure-dispersion-audit-tolerance-20261111'
PRIOR = RECOVERY/'membrane-pressure-followup-20261111'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate-root', required=True, type=Path)
    parser.add_argument('--candidate-binary', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    source, binary, output = args.candidate_root.resolve(), args.candidate_binary.resolve(), args.output.resolve()
    candidate = source/'gumol-sim/src/md/constraints.rs'
    if phase2.sha(candidate) != 'a264ee7fd1680fb873f51b4ae107ae89ba085fb0051e1ab675248243ac81b40f':
        raise ValueError('ordering candidate source differs')
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        for path in sorted((ROOT/crate/'src').rglob('*.rs')):
            if path.relative_to(ROOT) != Path('gumol-sim/src/md/constraints.rs') and phase2.sha(path) != phase2.sha(source/path.relative_to(ROOT)):
                raise ValueError(f'unexpected candidate source difference: {path}')
    if phase2.sha(ROOT/'examples/phase2_membrane_pressure.rs') != phase2.sha(source/'examples/phase2_membrane_pressure.rs'):
        raise ValueError('candidate pressure example differs')
    fresh_protocol = phase2.load_json(FRESH_PROTOCOL.read_text())
    protocol = phase2.load_json(REFERENCE.read_text())
    for path, key in ((AUDIT/'manifest.json', 'dispersion_audit_manifest_sha256'),
                      (PRIOR/'manifest.json', 'prior_pressure_manifest_sha256'),
                      (REFERENCE, 'reference_protocol_sha256')):
        if phase2.sha(path) != fresh_protocol[key]:
            raise ValueError(f'historical pressure ingredient differs: {path}')
    if phase2.sha(FRESH/'manifest.json') != '08b6dc991ad98e64e7e8121e27ce059277580ba4aca78e485c27675cfd367b41':
        raise ValueError('fresh pressure manifest differs')
    if phase2.sha(NATIVE/'manifest.json') != '5bbd566d148e9f93533bea658905d31a786c34d2fc8a269fbe7971d731bf38fd':
        raise ValueError('matched native manifest differs')
    fresh, native = (phase2.load_json((p/'manifest.json').read_text()) for p in (FRESH, NATIVE))
    audit, previous = (phase2.load_json((p/'manifest.json').read_text()) for p in (AUDIT, PRIOR))
    if fresh['status'] != 'fresh_saved_state_pressure_checks_passed' or audit['status'] != 'dispersion_convention_explains_bounded_offsets':
        raise ValueError('prior pressure or dispersion prerequisite did not pass')
    frames = {'popc': FRESH/'popc-pressure-input.json', 'walp': FRESH/'walp-fresh/state-2010.json'}
    tops = {'popc': BASE/'full-popc-source/popc-pairs-normalized.prmtop', 'walp': BASE/'walp-assembly-1/walp23-popc.prmtop'}
    coords = {'popc': POPC/'reconstructed-v1/100000/frame.inpcrd', 'walp': BASE/'walp-refine-5/stage-2.inpcrd'}
    for path in (*tops.values(), *coords.values(), *frames.values()):
        if native['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'physical input differs: {path}')
    for path in frames.values():
        if fresh['output_sha256'].get(str(path.relative_to(FRESH))) != phase2.sha(path):
            raise ValueError(f'fresh frame differs: {path}')
    old_captures = {}
    for kind in ('popc', 'walp'):
        case = next(c for c in previous['cases'] if c['kind'] == kind and c['state'] == 'minimized')
        path = PRIOR/(kind+'-minimized')/'capture.json'
        if phase2.sha(path) != case['output_sha256']['capture.json']:
            raise ValueError(f'prior dispersion reference differs: {kind}')
        old_captures[kind] = path
    reference_inputs = [ROOT/'scripts/phase2_membrane_pressure.py', ROOT/'scripts/phase2_membrane_reference.py',
                        ROOT/'scripts/phase2_geometry.py', ROOT/'scripts/phase2_pressure_dispersion_followup.py',
                        BASE/'walp-assembly-1/mapping.json',
                        ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb',
                        Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml']
    for path in reference_inputs:
        if fresh['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'independent reference input differs: {path}')
    files = [Path(__file__).resolve(), Path(phase2.__file__).resolve(), PROTOCOL, FRESH_PROTOCOL, REFERENCE,
             ROOT/'scripts/phase2_fresh_membrane_pressure.py', binary, candidate, source/'Cargo.lock',
             source/'examples/phase2_membrane_pressure.rs', FRESH/'manifest.json', NATIVE/'manifest.json',
             AUDIT/'manifest.json', PRIOR/'manifest.json', *frames.values(), *tops.values(), *coords.values(),
             *old_captures.values(), *reference_inputs]
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        files.extend(sorted((source/crate/'src').rglob('*.rs')))
    pins = {str(path): phase2.sha(path) for path in files}
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed_or_incomplete', 'input_sha256': pins,
              'numpy_version': np.__version__, 'openmm_version': openmm.version.version,
              'scope': 'Full-membrane local force-route molecular pressure; not NPT or equilibration.', 'cases': []}
    resources, limits = fresh_protocol['resources'], protocol['limits']
    for kind, step in (('popc', 1000), ('walp', 2010)):
        case = {'kind': kind, 'passed': False}
        try:
            directory = output/kind
            directory.mkdir()
            capture = run([binary, tops[kind], coords[kind], frames[kind], f'--state-step={step}'],
                          directory/'native', resources['wall_limit_seconds_per_native'], resources['address_limit_bytes'])
            phase2.write_json(directory/'capture.json', capture)
            refs = {}
            for level in ('coarse', 'fine'):
                ref_dir = directory/level
                refs[level] = run([sys.executable, ROOT/'scripts/phase2_membrane_pressure.py',
                                   '--output', ref_dir, '--worker', level, '--kind', kind,
                                   '--capture', directory/'capture.json', '--after-recovery-ensemble',
                                   RECOVERY/'long-ensemble', '--protocol', REFERENCE], ref_dir,
                                  resources['wall_limit_seconds_per_reference'], resources['address_limit_bytes'])
            coarse, fine = (np.load(directory/level/'forces.npy') for level in ('coarse', 'fine'))
            actual = np.asarray(capture['forces_kj_mol_nm'])
            if actual.shape != fine.shape or fine.shape != coarse.shape or not all(np.isfinite(x).all() for x in (actual, fine, coarse)):
                raise ValueError('force arrays are nonfinite or different shapes')
            native_fail = int(np.sum(np.abs(actual-fine) > limits['force_component_absolute_kj_mol_nm']
                                     + limits['force_component_relative']*np.abs(fine)))
            mesh_fail = int(np.sum(np.abs(coarse-fine) > limits['reference_force_convergence_absolute_kj_mol_nm']
                                   + limits['reference_force_convergence_relative']*np.abs(fine)))
            old = phase2.load_json(old_captures[kind].read_text())
            audit_case = next(c for c in audit['cases'] if c['kind'] == kind and c['diagnostic_passed'])
            correction = scaled_convention_difference(
                audit_case['analytic_force_tail_pressure_bar']-audit_case['reference_energy_tail_pressure_bar'],
                math.prod(old['box_nm']), math.prod(capture['box_nm']))
            axes = []
            for axis in range(3):
                a, b = (refs[level]['axes'][axis]['estimates'] for level in ('coarse', 'fine'))
                raw, observed = b[-1]['pressure_bar'], capture['pressure_bar'][axis]
                expected = raw+correction
                error = abs(observed-expected)
                limit = limits['pressure_absolute_bar']+limits['pressure_relative']*abs(expected)
                convergence = limits['strain_and_mesh_convergence_absolute_bar']+limits['strain_and_mesh_convergence_relative']*abs(expected)
                strain = abs(b[0]['pressure_bar']-raw)
                mesh = max(abs(x['pressure_bar']-y['pressure_bar']) for x, y in zip(a, b))
                if not all(math.isfinite(v) for v in (raw, observed, expected, error, limit, convergence, strain, mesh)):
                    raise ValueError('nonfinite pressure comparison')
                axes.append({'axis': axis, 'native_bar': observed, 'reference_before_correction_bar': raw,
                             'analytic_convention_correction_bar': correction, 'reference_bar': expected,
                             'unadjusted_error_bar': abs(observed-raw), 'error_bar': error, 'limit_bar': limit,
                             'strain_error_bar': strain, 'mesh_error_bar': mesh, 'convergence_limit_bar': convergence,
                             'passed': error <= limit and strain <= convergence and mesh <= convergence})
            geometry_error = max(capture['initial_geometry_error'], capture['post_step_geometry_error'])
            geometry = math.isfinite(geometry_error) and 0 <= geometry_error <= limits['geometry_relative']
            case.update(state_step=step, native_force_failures=native_fail,
                        reference_force_convergence_failures=mesh_fail, geometry_error=geometry_error,
                        geometry_passed=geometry, axes=axes,
                        passed=bool(geometry and native_fail == 0 and mesh_fail == 0 and all(a['passed'] for a in axes)))
        except Exception as error:
            case['failure'] = f'{type(error).__name__}: {error}'
        report['cases'].append(case)
        print(json.dumps({'kind': kind, 'passed': case['passed'], 'failure': case.get('failure')}), flush=True)
    if any(not Path(path).is_file() or phase2.sha(Path(path)) != digest for path, digest in pins.items()):
        report['failure'] = 'pinned input changed during comparisons'
    elif all(c['passed'] for c in report['cases']):
        report['status'] = 'membrane_pressure_comparisons_passed_qualification_open'
    else:
        report['status'] = 'membrane_pressure_comparisons_failed_or_incomplete'
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in sorted(output.rglob('*')) if p.is_file()}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] != 'membrane_pressure_comparisons_passed_qualification_open')


if __name__ == '__main__':
    raise SystemExit(main())
