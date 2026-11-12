#!/usr/bin/env python3
"""Compare two fresh membrane force-route pressure states with OpenMM."""
import argparse
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
import phase2
from phase2_pressure_dispersion_followup import scaled_convention_difference

ROOT = phase2.ROOT
BASE = ROOT/'dev_archive/generated/phase2-build'
RECOVERY = ROOT/'dev_archive/generated/phase2-recovery-20261110'
POPC = ROOT/'dev_archive/generated/phase2-zenodo-popc-reference-20261111'
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE/'fresh-membrane-pressure-protocol-v1.json'
REFERENCE = GATE/'recovery-membrane-pressure-protocol-v1.json'
PRIOR = RECOVERY/'membrane-pressure-followup-20261111'
PRESSURE_BINARY = ROOT/'target/release/examples/phase2_membrane_pressure'
WALP_BINARY = ROOT/'target/release/examples/phase2_fresh_walp_state'


def run(command, directory, timeout, memory, parse_json=True):
    directory.mkdir()
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    def bound():
        resource.setrlimit(resource.RLIMIT_AS, (memory, memory))
    started = time.monotonic()
    with (directory/'stdout').open('x') as out, (directory/'stderr').open('x') as err:
        process = subprocess.run([str(x) for x in command], cwd=directory, env=env,
                                 stdout=out, stderr=err, timeout=timeout, preexec_fn=bound)
    phase2.write_json(directory/'process.json', {'exit_code': process.returncode,
                                               'wall_seconds': time.monotonic()-started})
    if process.returncode:
        raise ValueError(f'{directory.name} exited {process.returncode}; see stderr')
    return phase2.load_json((directory/'stdout').read_text()) if parse_json else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    settings = phase2.load_json(REFERENCE.read_text())
    inputs = [(POPC/'same-state-pilot-1000step-acquisition-v1/manifest.json', 'popc_acquisition_manifest_sha256'),
              (POPC/'same-state-pilot-1000step-acquisition-v1/native/state-1000.json', 'popc_step_1000_sha256'),
              (POPC/'same-state-pilot-1000step-assessment-v1/manifest.json', 'popc_assessment_manifest_sha256'),
              (RECOVERY/'walp-heating/manifest.json', 'walp_heating_manifest_sha256'),
              (RECOVERY/'walp-heating/state-2000.json', 'walp_heating_step_2000_sha256'),
              (RECOVERY/'pressure-dispersion-audit-tolerance-20261111/manifest.json', 'dispersion_audit_manifest_sha256'),
              (PRIOR/'manifest.json', 'prior_pressure_manifest_sha256'), (REFERENCE, 'reference_protocol_sha256')]
    for path, key in inputs:
        if phase2.sha(path) != protocol[key]:
            raise ValueError(f'protocol input differs: {path}')
    acquisition = phase2.load_json(inputs[0][0].read_text())
    assessment = phase2.load_json(inputs[2][0].read_text())
    heating = phase2.load_json(inputs[3][0].read_text())
    audit = phase2.load_json(inputs[5][0].read_text())
    previous = phase2.load_json(inputs[6][0].read_text())
    if (assessment['status'] != 'same_state_force_and_constraint_checks_passed'
            or acquisition['output_sha256']['native/state-1000.json'] != phase2.sha(inputs[1][0])
            or heating['status'] != 'passed_bounded_heating_checks'
            or heating['output_sha256']['state-2000.json'] != phase2.sha(inputs[4][0])
            or audit['status'] != 'dispersion_convention_explains_bounded_offsets'):
        raise ValueError('input prerequisites did not pass')
    popc_top = BASE/'full-popc-source/popc-pairs-normalized.prmtop'
    popc_coords = POPC/'reconstructed-v1/100000/frame.inpcrd'
    walp_top = BASE/'walp-assembly-1/walp23-popc.prmtop'
    walp_coords = BASE/'walp-refine-5/stage-2.inpcrd'
    for path in (popc_top, popc_coords):
        if acquisition['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'POPC input differs: {path}')
    for path in (walp_top, walp_coords):
        if heating['input_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'WALP input differs: {path}')
    prior_captures = {}
    for kind in ('popc', 'walp'):
        case = next(c for c in previous['cases'] if c['kind'] == kind and c['state'] == 'minimized')
        path = PRIOR/(kind+'-minimized')/'capture.json'
        if phase2.sha(path) != case['output_sha256']['capture.json']:
            raise ValueError('prior dispersion volume changed')
        prior_captures[kind] = path
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'], 'cases': []}
    try:
        from openmm import app
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                 ROOT/'scripts/phase2_membrane_pressure.py', ROOT/'scripts/phase2_membrane_reference.py',
                 ROOT/'scripts/phase2_geometry.py', ROOT/'scripts/phase2_pressure_dispersion_followup.py',
                 ROOT/'examples/phase2_membrane_pressure.rs', ROOT/'examples/phase2_fresh_walp_state.rs',
                 PROTOCOL, GATE/'membrane-pressure-protocol-v1.json', ROOT/'Cargo.lock', PRESSURE_BINARY,
                 WALP_BINARY, popc_top, popc_coords, walp_top, walp_coords,
                 BASE/'walp-assembly-1/mapping.json',
                 ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb',
                 Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml',
                 *[path for path, _ in inputs], *prior_captures.values()]
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
        pins = phase2.snapshot_sources(list(dict.fromkeys(files)), output)
        report['input_sha256'] = pins
        resources = protocol['resources']
        memory = resources['address_limit_bytes']
        fresh = output/'walp-fresh'
        run([WALP_BINARY, walp_top, walp_coords, inputs[4][0], fresh], fresh,
            resources['wall_limit_seconds_per_native'], memory, parse_json=False)
        report['walp_fresh_geometry'] = phase2.verify_history(fresh/'constraints.jsonl', 10)
        popc_state = phase2.load_json(inputs[1][0].read_text())
        if popc_state['step'] != 1000:
            raise ValueError('POPC state step differs')
        popc_frame = {'schema_version': 1, 'kind': 'geometry-frame-not-restart', 'step': 1000,
                      **{k: popc_state[k] for k in ('positions_nm', 'velocities_nm_ps', 'box_nm', 'temperature_k')}}
        phase2.write_json(output/'popc-pressure-input.json', popc_frame)
        for kind, top, coords, saved, step in (
                ('popc', popc_top, popc_coords, output/'popc-pressure-input.json', 1000),
                ('walp', walp_top, walp_coords, fresh/'state-2010.json', 2010)):
            directory = output/kind
            directory.mkdir()
            capture = run([PRESSURE_BINARY, top, coords, saved, f'--state-step={step}'],
                          directory/'native', resources['wall_limit_seconds_per_native'], memory)
            phase2.write_json(directory/'capture.json', capture)
            refs = {}
            for level in ('coarse', 'fine'):
                ref_dir = directory/level
                refs[level] = run([sys.executable, ROOT/'scripts/phase2_membrane_pressure.py',
                                   '--output', ref_dir, '--worker', level, '--kind', kind,
                                   '--capture', directory/'capture.json', '--after-recovery-ensemble',
                                   RECOVERY/'long-ensemble', '--protocol', REFERENCE], ref_dir,
                                  resources['wall_limit_seconds_per_reference'], memory)
            coarse, fine = (np.load(directory/level/'forces.npy') for level in ('coarse', 'fine'))
            actual = np.asarray(capture['forces_kj_mol_nm'])
            native_fail = int(np.sum(np.abs(actual-fine) > .01+1e-4*np.abs(fine)))
            mesh_fail = int(np.sum(np.abs(coarse-fine) > .001+1e-5*np.abs(fine)))
            old_capture = phase2.load_json(prior_captures[kind].read_text())
            audit_case = next(c for c in audit['cases'] if c['kind'] == kind and c['diagnostic_passed'])
            correction = scaled_convention_difference(
                audit_case['analytic_force_tail_pressure_bar']-audit_case['reference_energy_tail_pressure_bar'],
                math.prod(old_capture['box_nm']), math.prod(capture['box_nm']))
            axes = []
            for axis in range(3):
                a, b = (refs[level]['axes'][axis]['estimates'] for level in ('coarse', 'fine'))
                raw, native = b[-1]['pressure_bar'], capture['pressure_bar'][axis]
                expected = raw+correction
                error = abs(native-expected)
                limit = .1+1e-4*abs(expected)
                convergence = .05+5e-5*abs(expected)
                strain = abs(b[0]['pressure_bar']-raw)
                mesh = max(abs(x['pressure_bar']-y['pressure_bar']) for x, y in zip(a, b))
                axes.append({'axis': axis, 'native_bar': native, 'reference_before_correction_bar': raw,
                             'analytic_convention_correction_bar': correction, 'reference_bar': expected,
                             'unadjusted_error_bar': abs(native-raw), 'error_bar': error, 'limit_bar': limit,
                             'strain_error_bar': strain, 'mesh_error_bar': mesh, 'convergence_limit_bar': convergence,
                             'passed': error <= limit and strain <= convergence and mesh <= convergence})
            geometry = max(capture['initial_geometry_error'], capture['post_step_geometry_error']) <= 1e-4
            passed = geometry and native_fail == 0 and mesh_fail == 0 and all(a['passed'] for a in axes)
            case = {'kind': kind, 'state_step': step, 'native_force_failures': native_fail,
                    'reference_force_convergence_failures': mesh_fail, 'geometry_passed': geometry,
                    'axes': axes, 'passed': passed}
            report['cases'].append(case)
            phase2.write_json(directory/'result.json', case)
            print(json.dumps(case), flush=True)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('pressure input changed')
        report['status'] = 'fresh_saved_state_pressure_checks_passed' if all(c['passed'] for c in report['cases']) else 'fresh_saved_state_pressure_checks_unresolved'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
