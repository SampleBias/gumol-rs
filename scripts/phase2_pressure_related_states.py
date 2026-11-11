#!/usr/bin/env python3
"""Prospective dispersion-convention comparison on related membrane frames."""
import argparse
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys

import numpy as np
import phase2
from phase2_pressure_dispersion_followup import scaled_convention_difference

ROOT = phase2.ROOT
BASE = ROOT / 'dev_archive/generated/phase2-build'
RECOVERY = ROOT / 'dev_archive/generated/phase2-recovery-20261110'
GATE = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE / 'pressure-dispersion-related-state-protocol-v1.json'
PRESSURE = GATE / 'recovery-membrane-pressure-protocol-v1.json'


def run(command, directory, limit, memory):
    directory.mkdir()
    def bound():
        resource.setrlimit(resource.RLIMIT_AS, (memory, memory))
    env = dict(os.environ, RAYON_NUM_THREADS='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    with (directory / 'stdout').open('x') as out, (directory / 'stderr').open('x') as err:
        child = subprocess.run(command, env=env, stdout=out, stderr=err, timeout=limit, preexec_fn=bound)
    phase2.write_json(directory / 'process.json', {'exit_code': child.returncode})
    if child.returncode:
        raise ValueError(f'{directory.name} exited {child.returncode}; see stderr')
    return phase2.load_json((directory / 'stdout').read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    binary, output = args.binary.resolve(), args.output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    settings = phase2.load_json(PRESSURE.read_text())
    if protocol['schema_version'] != 1 or protocol['frame_step'] != 1000:
        raise ValueError('unsupported related-state protocol')
    audit_path = RECOVERY / 'pressure-dispersion-audit-tolerance-20261111/manifest.json'
    prior = RECOVERY / 'membrane-pressure-followup-20261111'
    if phase2.sha(audit_path) != protocol['audit_manifest_sha256']:
        raise ValueError('audit bytes differ from prospective protocol')
    audit = phase2.load_json(audit_path.read_text())
    if audit['status'] != 'dispersion_convention_explains_bounded_offsets':
        raise ValueError('dispersion audit did not complete')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'cases': [], 'scope': protocol['scope']}
    try:
        from openmm import app
        files = [Path(__file__).resolve(), ROOT/'scripts/phase2_membrane_pressure.py',
                 ROOT/'scripts/phase2_membrane_reference.py', ROOT/'scripts/phase2_geometry.py',
                 ROOT/'scripts/phase2_pressure_dispersion_followup.py', ROOT/'scripts/phase2.py',
                 ROOT/'examples/phase2_membrane_pressure.rs', binary, PROTOCOL, PRESSURE,
                 GATE/'membrane-pressure-protocol-v1.json', audit_path, prior/'manifest.json',
                 BASE/'full-popc-source/popc-pairs-normalized.prmtop',
                 BASE/'walp-assembly-1/walp23-popc.prmtop', BASE/'walp-assembly-1/mapping.json',
                 ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb',
                 Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml', ROOT/'Cargo.lock']
        for crate in ('gumol-core', 'gumol-input', 'gumol-sim'):
            files.extend(sorted((ROOT/crate/'src').rglob('*.rs')))
        for kind in ('popc', 'walp'):
            heating = RECOVERY/(kind+'-heating')
            frame = heating/'state-1000.json'
            manifest = phase2.load_json((heating/'manifest.json').read_text())
            if (manifest['status'] != 'passed_bounded_heating_checks'
                    or phase2.sha(frame) != protocol['frames'][kind]
                    or manifest['output_sha256']['state-1000.json'] != phase2.sha(frame)):
                raise ValueError('heating frame differs from its completed attempt')
            prep = BASE/('full-popc-continuous-9' if kind == 'popc' else 'walp-refine-5')
            files.extend([frame, heating/'manifest.json', prep/'stage-2.inpcrd', prep/'manifest.json',
                          prior/(kind+'-minimized')/'capture.json'])
        report['input_sha256'] = phase2.snapshot_sources(list(dict.fromkeys(files)), output)
        memory = settings['resource']['address_limit_bytes']
        for kind in ('popc', 'walp'):
            case_dir = output/kind
            case_dir.mkdir()
            top = BASE/('full-popc-source/popc-pairs-normalized.prmtop' if kind == 'popc'
                       else 'walp-assembly-1/walp23-popc.prmtop')
            coords = BASE/('full-popc-continuous-9/stage-2.inpcrd' if kind == 'popc'
                          else 'walp-refine-5/stage-2.inpcrd')
            frame = RECOVERY/(kind+'-heating')/'state-1000.json'
            capture = run([str(binary), str(top), str(coords), str(frame), '--state-step=1000'],
                          case_dir/'native', settings['resource']['wall_limit_seconds_per_native'], memory)
            phase2.write_json(case_dir/'capture.json', capture)
            refs = {}
            for level in ('coarse', 'fine'):
                ref_dir = case_dir/level
                refs[level] = run([sys.executable, str(ROOT/'scripts/phase2_membrane_pressure.py'),
                                   '--output', str(ref_dir), '--worker', level, '--kind', kind,
                                   '--capture', str(case_dir/'capture.json'), '--after-recovery-ensemble',
                                   str(RECOVERY/'long-ensemble'), '--protocol', str(PRESSURE)],
                                  ref_dir, settings['resource']['wall_limit_seconds_per_reference'], memory)
            coarse, fine = (np.load(case_dir/level/'forces.npy') for level in ('coarse', 'fine'))
            actual = np.asarray(capture['forces_kj_mol_nm'])
            native_failures = int(np.sum(np.abs(actual-fine) > .01+1e-4*np.abs(fine)))
            mesh_failures = int(np.sum(np.abs(coarse-fine) > .001+1e-5*np.abs(fine)))
            prior_capture = phase2.load_json((prior/(kind+'-minimized')/'capture.json').read_text())
            audit_case = next(c for c in audit['cases'] if c['kind'] == kind and c['diagnostic_passed'])
            correction = scaled_convention_difference(
                audit_case['analytic_force_tail_pressure_bar'] - audit_case['reference_energy_tail_pressure_bar'],
                math.prod(prior_capture['box_nm']), math.prod(capture['box_nm']))
            axes = []
            for axis in range(3):
                a, b = (refs[level]['axes'][axis]['estimates'] for level in ('coarse', 'fine'))
                expected = b[-1]['pressure_bar'] + correction
                error = abs(capture['pressure_bar'][axis]-expected)
                limit = .1 + 1e-4*abs(expected)
                convergence = .05 + 5e-5*abs(expected)
                strain = abs(b[0]['pressure_bar']-b[-1]['pressure_bar'])
                mesh = max(abs(x['pressure_bar']-y['pressure_bar']) for x,y in zip(a,b))
                axes.append({'axis':axis, 'native_bar':capture['pressure_bar'][axis],
                             'reference_before_correction_bar':b[-1]['pressure_bar'],
                             'analytic_convention_correction_bar':correction, 'reference_bar':expected,
                             'error_bar':error, 'limit_bar':limit, 'strain_error_bar':strain,
                             'mesh_error_bar':mesh, 'convergence_limit_bar':convergence,
                             'passed':error <= limit and strain <= convergence and mesh <= convergence})
            geometry = max(capture['initial_geometry_error'], capture['post_step_geometry_error']) <= 1e-4
            passed = geometry and native_failures == 0 and mesh_failures == 0 and all(a['passed'] for a in axes)
            result = {'kind':kind, 'status':'passed_related_state_checks' if passed else 'unresolved',
                      'native_force_failures':native_failures, 'reference_force_convergence_failures':mesh_failures,
                      'geometry_passed':geometry, 'axes':axes}
            report['cases'].append(result)
            phase2.write_json(case_dir/'result.json', result)
            print(json.dumps(result), flush=True)
        if any(phase2.sha(path) != digest for path,digest in report['input_sha256'].items()):
            raise ValueError('related-state input changed')
        report['status'] = ('passed_related_state_checks' if all(c['status']=='passed_related_state_checks' for c in report['cases'])
                            else 'unresolved')
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status':report['status'], 'failure':report.get('failure')}), flush=True)
    return int(report['status']=='failed')


if __name__ == '__main__':
    raise SystemExit(main())
