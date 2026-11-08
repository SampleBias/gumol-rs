#!/usr/bin/env python3
"""Compare an isolated Ewald parameter-selection candidate against OpenMM."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

import prepare_elongated_ewald_probe as prepare

ROOT = Path(__file__).resolve().parents[2]
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine'
FIXTURE = ROOT/'dev_archive/generated/popc-patch-smoke-20261108/fixture'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('baseline', 'candidate', 'candidate-source', 'python', 'work-dir', 'output'):
        parser.add_argument('--'+arg, type=Path, required=True)
    args = parser.parse_args()
    if args.work_dir.exists() or args.output.exists():
        raise FileExistsError('use new work and report paths')
    original = (ROOT/prepare.REL).read_text()
    if (args.candidate_source/prepare.REL).read_text() != prepare.candidate(original):
        raise ValueError('candidate source differs from declared variant')
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        for path in (ROOT/crate/'src').rglob('*.rs'):
            relative = path.relative_to(ROOT)
            if relative != prepare.REL and sha(path) != sha(args.candidate_source/relative):
                raise ValueError(f'unexpected candidate source difference: {relative}')
    example = ROOT/'examples/phase2_elongated_ewald.rs'
    if sha(example) != sha(args.candidate_source/'examples/phase2_elongated_ewald.rs'):
        raise ValueError('candidate example differs')
    manifest = json.loads((FIXTURE/'fixture.json').read_text())
    evidence = json.loads((GATE/'popc-patch-smoke-evidence.json').read_text())
    if sha(FIXTURE/'fixture.json') != evidence['fixture_manifest_sha256']:
        raise ValueError('fixture manifest differs from prior evidence')
    for file, key in (('popc-smoke.prmtop', 'topology_sha256'), ('popc-smoke.inpcrd', 'coordinates_sha256')):
        if sha(FIXTURE/file) != manifest[key]:
            raise ValueError('fixture differs from prior evidence')
    paths = [args.baseline, args.candidate, example, ROOT/prepare.REL, args.candidate_source/prepare.REL,
             ROOT/'research-results/20261030-sod3-cxcr4/compare_popc_smoke_static.py',
             GATE/'ELONGATED_EWALD_PROJECTION_PROTOCOL.md', GATE/'elongated-ewald-long-axis-experimental.patch',
             FIXTURE/'popc-smoke.prmtop', FIXTURE/'popc-smoke.inpcrd']
    pins = {str(path): sha(path) for path in paths}
    env = dict(os.environ, RAYON_NUM_THREADS='4', OMP_NUM_THREADS='1', OPENMM_CPU_THREADS='1')
    args.work_dir.mkdir(parents=True)
    report = {'schema_version': 1, 'kind': 'elongated-ewald-diagnostic', 'status': 'incomplete',
              'input_sha256': pins, 'cases': [], 'failure': None,
              'limitations': 'One cropped POPC Amber snapshot; matching nominal tolerances do not fix the same reciprocal parameters; no independent force-field import or ensemble validation.'}
    try:
        for tolerance in (1e-5, 1e-7):
            case = {'tolerance': tolerance, 'arms': {}}
            report['cases'].append(case)
            for mode, binary in (('baseline', args.baseline), ('long-axis-candidate', args.candidate)):
                stem = f'{mode}-{tolerance:.0e}'
                snapshot, stderr = args.work_dir/(stem+'.txt'), args.work_dir/(stem+'.stderr')
                command = [str(binary), str(FIXTURE/'popc-smoke.prmtop'), str(FIXTURE/'popc-smoke.inpcrd'), str(tolerance)]
                started = time.monotonic()
                with snapshot.open('xb') as out, stderr.open('xb') as err:
                    result = subprocess.run(command, stdout=out, stderr=err, env=env, timeout=300)
                elapsed = time.monotonic()-started
                if result.returncode:
                    raise RuntimeError(f'{stem} failed: {stderr.read_text()[-1500:]}')
                match = re.search(r'alpha_per_angstrom ([0-9.eE+-]+) kmax (\d+)', stderr.read_text())
                if not match:
                    raise ValueError('missing Ewald parameters')
                compare = subprocess.run([str(args.python), str(ROOT/'research-results/20261030-sod3-cxcr4/compare_popc_smoke_static.py'),
                                          str(FIXTURE), str(snapshot), '--ewald-tolerance', str(tolerance)],
                                         capture_output=True, text=True, env=env, timeout=300, check=True)
                comparison = json.loads(compare.stdout)
                case['arms'][mode] = {'alpha_per_angstrom': float(match[1]), 'kmax': int(match[2]),
                                      'elapsed_seconds': elapsed, 'snapshot_sha256': sha(snapshot),
                                      'stderr_sha256': sha(stderr), 'comparison': comparison}
            a, b = case['arms']['baseline'], case['arms']['long-axis-candidate']
            if abs(a['alpha_per_angstrom']-b['alpha_per_angstrom']) > 1e-14:
                raise ValueError('candidate changed Ewald splitting alpha')
            old, new = a['comparison'], b['comparison']
            if abs(old['openmm_energy_kj_mol']-new['openmm_energy_kj_mol']) > 1e-7:
                raise ValueError('OpenMM reference changed between arms')
            case['checks'] = {
                'energy_improved_tenfold': abs(new['energy_difference_kj_mol']) <= abs(old['energy_difference_kj_mol']) / 10,
                'force_rms_improved_tenfold': new['force_component_rms_difference_kj_mol_nm'] <= old['force_component_rms_difference_kj_mol_nm'] / 10,
                'tight_energy_below_1_kj_mol': tolerance != 1e-7 or abs(new['energy_difference_kj_mol']) < 1,
                'tight_force_rms_below_0_05_kj_mol_nm': tolerance != 1e-7 or new['force_component_rms_difference_kj_mol_nm'] < 0.05,
            }
        if any(sha(Path(path)) != expected for path, expected in pins.items()):
            raise ValueError('inputs changed during comparison')
        report['status'] = 'passed' if all(all(case['checks'].values()) for case in report['cases']) else 'failed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    with args.output.open('x') as file:
        json.dump(report, file, indent=2, allow_nan=False)
        file.write('\n')
    print(json.dumps({'status': report['status'], 'failure': report['failure'], 'cases': [
        {'tolerance': c['tolerance'], 'checks': c.get('checks')} for c in report['cases']]}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
