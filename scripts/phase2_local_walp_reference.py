#!/usr/bin/env python3
"""Compare the local WALP23/POPC assembly with independent OpenMM ingredients."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import time

import phase2
import phase2_molecular_npt

ROOT = phase2.ROOT
RESEARCH = ROOT / 'research-results/20261030-sod3-cxcr4'
PROTOCOL = RESEARCH / 'gates/20261109/phase-02-build/local-walp-static-reference-protocol-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--assembly', type=Path, required=True)
    parser.add_argument('--conversion', type=Path, required=True)
    parser.add_argument('--popc-reference', type=Path, required=True)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--worker', choices=['1e-9', '1e-10'])
    args = parser.parse_args()
    args.assembly, args.conversion, args.popc_reference, args.binary, args.output = (p.resolve() for p in
        (args.assembly, args.conversion, args.popc_reference, args.binary, args.output))
    assembly = args.assembly / 'assembly'
    amber = args.conversion / 'converted/popc-pairs-normalized.prmtop'
    restart = args.conversion / 'converted/popc-pairs.inpcrd'
    if args.worker:
        sys.path.insert(0, str(RESEARCH))
        import validate_walp23_popc_static as static
        static.ASSEMBLY, static.OUT = assembly, args.output
        static.bounded.AMBER, static.bounded.CRD = amber, restart
        static.reference(args.worker)
        return 0
    protocol = phase2.load_json(PROTOCOL.read_text())
    for directory, key in ((args.assembly, 'assembly_manifest_sha256'), (args.conversion, 'conversion_manifest_sha256'),
                           (args.popc_reference, 'popc_reference_manifest_sha256')):
        if phase2.sha(directory / 'manifest.json') != protocol[key]:
            raise ValueError(f'prerequisite manifest differs: {directory}')
    prior = phase2.load_json((args.assembly / 'manifest.json').read_text())
    conversion = phase2.load_json((args.conversion / 'manifest.json').read_text())
    reference = phase2.load_json((args.popc_reference / 'manifest.json').read_text())
    if prior['status'] != 'local_assembly_audit_passed' or reference['status'] != 'fixed_state_comparison_passed':
        raise ValueError('assembly or independent POPC reference did not pass')
    for name, digest in prior['output_sha256'].items():
        if phase2.sha(assembly / name) != digest:
            raise ValueError(f'assembly output changed: {name}')
    for path in (amber, restart):
        if phase2.sha(path) != conversion['comparison_to_historical'][path.name]['sha256'] or reference['source_sha256'].get(str(path)) != phase2.sha(path):
            raise ValueError(f'POPC input differs: {path}')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    import numpy as np
    import openmm.app as app
    sys.path.insert(0, str(RESEARCH))
    import validate_walp23_popc_static as static
    import validate_walp23_water as checks
    xml = Path(app.__file__).resolve().parent / 'data/amber14/protein.ff14SB.xml'
    if prior['source_sha256'].get(str(xml)) != phase2.sha(xml):
        raise ValueError('protein XML differs from the assembly')
    args.output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', ROOT / 'scripts/phase2_molecular_npt.py',
             ROOT / 'scripts/phase2_nve.py', ROOT / 'examples/phase2_pme_configured_virial.rs', ROOT / 'Cargo.lock',
             RESEARCH / 'validate_walp23_popc_static.py', RESEARCH / 'validate_walp23_water.py',
             RESEARCH / 'validate_popc_source_gromacs.py', static.PEPTIDE, PROTOCOL, phase2.PROFILE, xml,
             args.binary, amber, restart, assembly / 'mapping.json', assembly / 'walp23-popc.prmtop',
             assembly / 'walp23-popc.inpcrd', args.assembly / 'manifest.json', args.conversion / 'manifest.json',
             args.popc_reference / 'manifest.json']
    pins = phase2.snapshot_sources(files, args.output)
    git = lambda *parts: subprocess.check_output(['git', '-C', str(ROOT), *parts])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    (args.output / 'tracked.patch').write_bytes(diff)
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins, 'source_commit': commit,
              'tracked_diff_sha256': phase2.sha(args.output / 'tracked.patch'), 'reference_versions': versions,
              'runs': [], 'scope': protocol['interpretation']}
    env = {**os.environ, 'RAYON_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1'}
    try:
        def execute(command, label, timeout):
            started = time.monotonic()
            with (args.output / f'{label}.stdout').open('x') as stdout, (args.output / f'{label}.stderr').open('x') as stderr:
                code, rss = phase2_molecular_npt.capture_process(command, stdout, stderr, env, timeout, False)
            report['runs'].append({'label': label, 'command': command, 'exit_code': code,
                                   'peak_rss_kib': rss, 'elapsed_seconds': time.monotonic()-started})
            if code:
                raise RuntimeError(f'{label} failed; see retained stderr')
            print(f'{label}: completed', flush=True)
        base = [sys.executable, str(Path(__file__).resolve()), '--assembly', str(args.assembly),
                '--conversion', str(args.conversion), '--popc-reference', str(args.popc_reference),
                '--binary', str(args.binary), '--output', str(args.output)]
        for accuracy in ('1e-9', '1e-10'):
            execute(base + ['--worker', accuracy], f'reference-{accuracy}', 240)
        execute([str(args.binary), str(assembly / 'walp23-popc.prmtop'),
                 str(assembly / 'walp23-popc.inpcrd'), '1e-9'], 'gumol', 600)
        static.OUT = args.output
        energy, forces = static.parse_gumol(30976)
        loose, tight = np.load(args.output / 'reference-1e-9.npz'), np.load(args.output / 'reference-1e-10.npz')
        ref_energy = float(tight['energy'])
        report['energies_kj_mol'] = {'gumol': energy, 'reference': ref_energy}
        report['energy_error'] = abs(energy-ref_energy)
        report['energy_limit'] = .01 + 1e-5 * abs(ref_energy)
        report['reference_energy_error'] = abs(float(loose['energy'])-ref_energy)
        report['reference_energy_limit'] = 1e-5 + 1e-7 * abs(ref_energy)
        report['force'] = checks.compare(forces, tight['forces'], 30976, .01, 1e-4)
        report['reference_force'] = checks.compare(loose['forces'], tight['forces'], 30976, 1e-5, 1e-7)
        report['output_sha256'] = {name: phase2.sha(args.output / name) for name in
                                   ('reference-1e-9.npz', 'reference-1e-10.npz', 'gumol.stdout')}
        if any(phase2.sha(path) != digest for path, digest in pins.items()) or git('diff', '--binary') != diff or git('rev-parse', 'HEAD').decode().strip() != commit:
            raise ValueError('tracked source, pinned input or HEAD changed during check')
        passed = (report['energy_error'] <= report['energy_limit'] and
                  report['reference_energy_error'] <= report['reference_energy_limit'] and
                  report['force']['components_over_limit'] == 0 and
                  report['reference_force']['components_over_limit'] == 0)
        report['status'] = 'fixed_state_comparison_passed' if passed else 'fixed_state_comparison_failed'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(args.output / 'manifest.json', report)
    print(f"{report['status']}: {args.output / 'manifest.json'}")
    return 0 if report['status'] == 'fixed_state_comparison_passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
