#!/usr/bin/env python3
"""Compare isolated ordered constraints with independent branch references."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy
import openmm

import phase2

ROOT = phase2.ROOT
RESEARCH = ROOT/'research-results/20261030-sod3-cxcr4'
sys.path.insert(0, str(RESEARCH))
import fullstep_pressure_reference as prior
import validate_coupled_constraint_pressure as coupled
import validate_hydrogen_branch_gmx_settings as pressure
import validate_hydrogen_branch_gumol_nve as nve

GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE/'CONSTRAINT_ORDER_BRANCH_REFERENCE_20261116.md'
SNAPSHOT = ROOT/'dev_archive/generated/phase2-zenodo-popc-reference-20261111/short-dynamics-v1/sources'
GMX_HASH = '9725230332a602995e9acbadda5375c46cb39b869ffcaa2b4a6aa9b23dcea490'
LIB_HASH = '8fc2b8c3a1ca0898bfdc2389ad8cbe5f2374ca8a785797068158f2c00c5c8899'
CANDIDATE_HASH = 'a264ee7fd1680fb873f51b4ae107ae89ba085fb0051e1ab675248243ac81b40f'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate-root', required=True, type=Path)
    parser.add_argument('--candidate-target', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    candidate, target, output = args.candidate_root.resolve(), args.candidate_target.resolve(), args.output.resolve()
    source = candidate/'gumol-sim/src/md/constraints.rs'
    if phase2.sha(source) != CANDIDATE_HASH:
        raise ValueError('candidate constraint source differs from frozen ordering candidate')
    if subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip() != '08d7ff361fb42d30dc3d725964c6b651f31e1d57':
        raise ValueError('repository HEAD differs from frozen candidate baseline')
    nve_binary = target/'release/examples/phase2_hydrogen_branch_nve'
    pressure_binary = target/'release/examples/phase2_hydrogen_branch_pressure'
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        for original in sorted((ROOT/crate/'src').rglob('*.rs')):
            copied = candidate/original.relative_to(ROOT)
            if original.relative_to(ROOT) != Path('gumol-sim/src/md/constraints.rs') and phase2.sha(copied) != phase2.sha(original):
                raise ValueError(f'candidate source differs outside ordering patch: {original}')
    for rel in ('Cargo.lock', 'examples/phase2_hydrogen_branch_nve.rs', 'examples/phase2_hydrogen_branch_pressure.rs'):
        if phase2.sha(candidate/rel) != phase2.sha(ROOT/rel):
            raise ValueError(f'candidate input differs: {rel}')
    gmx_snapshot = SNAPSHOT/GMX_HASH/'gmx_d'
    lib_snapshot = SNAPSHOT/LIB_HASH/'libgromacs_d.so.9.0.0'
    if phase2.sha(gmx_snapshot) != GMX_HASH or phase2.sha(lib_snapshot) != LIB_HASH:
        raise ValueError('GROMACS snapshot differs from historical pinned binary/library')
    inputs = [PROTOCOL, GATE/'water-constraint-order-candidate-20261116.patch', source,
              nve_binary, pressure_binary, candidate/'Cargo.lock',
              candidate/'examples/phase2_hydrogen_branch_nve.rs',
              candidate/'examples/phase2_hydrogen_branch_pressure.rs',
              Path(__file__).resolve(), Path(nve.__file__).resolve(), Path(pressure.__file__).resolve(),
              Path(prior.__file__).resolve(), Path(coupled.__file__).resolve(),
              Path(openmm.__file__).resolve(), Path(openmm._openmm.__file__).resolve(),
              nve.PROTOCOL, pressure.PROTOCOL, pressure.SETTINGS_PROTOCOL,
              pressure.FIRST_REPORT, pressure.PRIOR_REPORT, gmx_snapshot, lib_snapshot]
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        inputs.extend(sorted((candidate/crate/'src').rglob('*.rs')))
    pins = {str(p): phase2.sha(p) for p in inputs}
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed_or_incomplete', 'input_sha256': pins,
              'candidate_source_commit': '08d7ff361fb42d30dc3d725964c6b651f31e1d57',
              'numpy_version': numpy.__version__, 'openmm_version': openmm.version.version,
              'scope': 'Synthetic fixed-cell NVE and synchronized pressure diagnostics; not molecular-MC NPT or membrane qualification.',
              'nve_limits': nve.LIMITS, 'pressure_limits': pressure.LIMITS,
              'nve_cases': [], 'pressure_cases': []}
    try:
        ref = output/'reference'
        ref.mkdir()
        gmx, lib = ref/'gmx_d', ref/'libgromacs_d.so.9.0.0'
        shutil.copyfile(gmx_snapshot, gmx)
        shutil.copyfile(lib_snapshot, lib)
        gmx.chmod(0o755)
        (ref/'libgromacs_d.so.9').symlink_to(lib.name)
        if phase2.sha(gmx) != GMX_HASH or phase2.sha(lib) != LIB_HASH:
            raise ValueError('recovered reference copy differs')
        env = {k: v for k, v in os.environ.items() if not k.startswith('LD_')}
        env.update(LD_LIBRARY_PATH=str(ref), OMP_NUM_THREADS='1', RAYON_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        version = subprocess.check_output([str(gmx), '--version'], env=env, text=True, stderr=subprocess.STDOUT, timeout=120)
        if 'Precision:           double' not in version or 'GROMACS version:     2024.5' not in version:
            raise ValueError('unexpected GROMACS reference version')
        report['gromacs_version'] = version
        nve.BINARY = nve_binary
        pressure.BINARY = pressure_binary
        pressure.GMX = gmx
        for cell in (0, 1):
            for dt in (1., 2.):
                case = nve.run_case(cell, dt)
                report['nve_cases'].append(case)
                print(json.dumps({'kind': 'nve', 'cell': cell, 'dt_fs': dt, 'passed': case['passed'], 'failure': case['failure']}), flush=True)
        cases = output/'pressure'
        cases.mkdir()
        for cell in (0, 1):
            for dt in (1., 2.):
                case = pressure.run_case(cases, cell, dt, env)
                if case.get('comparison'):
                    comparison = case['comparison']
                    # The original comparator records absolute nm error against a 0.109 nm target.
                    case['saved_geometry_guard'] = {
                        engine: {'max_relative_error': comparison[f'max_{engine}_bond_error_nm']/.109,
                                 'within_1e-4': comparison[f'max_{engine}_bond_error_nm']/.109 <= 1e-4}
                        for engine in ('gumol', 'reference')}
                report['pressure_cases'].append(case)
                print(json.dumps({'kind': 'pressure', 'cell': cell, 'dt_fs': dt, 'passed': case['passed'], 'failure': case['failure']}), flush=True)
        if any(not Path(path).is_file() or phase2.sha(Path(path)) != digest for path, digest in pins.items()):
            raise ValueError('pinned input changed during comparisons')
        if all(c['passed'] for c in report['nve_cases']+report['pressure_cases']):
            geometry_ok = all(all(g['within_1e-4'] for g in c['saved_geometry_guard'].values()) for c in report['pressure_cases'])
            report['status'] = ('branch_reference_comparisons_passed_geometry_guard_met' if geometry_ok
                                else 'branch_reference_comparisons_passed_geometry_guard_open')
        else:
            report['status'] = 'branch_reference_comparisons_failed_or_incomplete'
    except Exception as error:
        report['failure'] = f'{type(error).__name__}: {error}'
    report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in sorted(output.rglob('*'))
                               if p.is_file() and not p.is_symlink()}
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure')}, allow_nan=False), flush=True)
    return int(report['status'] != 'branch_reference_comparisons_passed_geometry_guard_met')


if __name__ == '__main__':
    raise SystemExit(main())
