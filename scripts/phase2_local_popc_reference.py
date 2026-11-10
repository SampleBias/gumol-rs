#!/usr/bin/env python3
"""Compare a fresh POPC Amber conversion with the original GROMACS source."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import time

import phase2

ROOT = phase2.ROOT
RESEARCH = ROOT / 'research-results/20261030-sod3-cxcr4'
PROTOCOL = RESEARCH / 'gates/20261109/phase-02-build/local-popc-source-reference-protocol-v1.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--conversion', type=Path, required=True)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    conversion, binary, output = (p.resolve() for p in (args.conversion, args.binary, args.output))
    protocol = phase2.load_json(PROTOCOL.read_text())
    if phase2.sha(conversion / 'manifest.json') != protocol['conversion_manifest_sha256']:
        raise ValueError('conversion manifest differs')
    conversion_manifest = phase2.load_json((conversion / 'manifest.json').read_text())
    if conversion_manifest['status'] != 'local_conversion_completed_unqualified':
        raise ValueError('conversion did not complete')
    topology, coordinates = RESEARCH / 'source/zenodo-popc.top', RESEARCH / 'source/zenodo-popc.gro'
    gmx_dir = ROOT / 'dev_archive/generated/elongated-ewald-projection-20261108/binaries'
    gmx, library = gmx_dir / 'gmx_d', gmx_dir / 'libgromacs_d.so.9.0.0'
    for path, key in ((topology, 'source_topology_sha256'), (coordinates, 'source_coordinates_sha256'),
                      (gmx, 'gromacs_binary_sha256'), (library, 'gromacs_library_sha256')):
        if phase2.sha(path) != protocol[key]:
            raise ValueError(f'input differs: {path}')
    amber = conversion / 'converted/popc-pairs-normalized.prmtop'
    restart = conversion / 'converted/popc-pairs.inpcrd'
    for path in (amber, restart):
        if phase2.sha(path) != conversion_manifest['comparison_to_historical'][path.name]['sha256']:
            raise ValueError(f'conversion file differs: {path}')
    versions = phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
    sys.path.insert(0, str(RESEARCH))
    import validate_popc_source_gromacs as original
    import numpy as np
    from openmm import app, unit

    output.mkdir(parents=True, exist_ok=False)
    files = [Path(__file__).resolve(), ROOT / 'scripts/phase2.py', PROTOCOL, phase2.PROFILE,
             RESEARCH / 'validate_popc_source_gromacs.py', ROOT / 'examples/phase2_pme_configured_virial.rs',
             ROOT / 'Cargo.lock', binary, gmx, library, topology, coordinates, amber, restart,
             conversion / 'manifest.json']
    pins = phase2.snapshot_sources(files, output)
    git = lambda *args: subprocess.check_output(['git', '-C', str(ROOT), *args])
    commit, diff = git('rev-parse', 'HEAD').decode().strip(), git('diff', '--binary')
    (output / 'tracked.patch').write_bytes(diff)
    libdir = output / 'lib'
    libdir.mkdir()
    (libdir / 'libgromacs_d.so.9').symlink_to(library)
    env = {**os.environ, 'LD_LIBRARY_PATH': str(libdir), 'RAYON_NUM_THREADS': '1',
           'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
    report = {'schema_version': 1, 'status': 'incomplete', 'source_sha256': pins,
              'source_commit': commit, 'tracked_diff_sha256': phase2.sha(output / 'tracked.patch'),
              'reference_versions': versions, 'runs': [], 'scope': protocol['interpretation']}

    def run(command, directory, label, answer=None, timeout=180):
        command = [str(value) for value in command]
        started = time.monotonic()
        with (directory / f'{label}.stdout').open('x') as stdout, (directory / f'{label}.stderr').open('x') as stderr:
            result = subprocess.run(command, cwd=directory, env=env, input=answer, text=True,
                                    stdout=stdout, stderr=stderr, timeout=timeout, check=False)
        item = {'label': label, 'directory': str(directory), 'command': command, 'exit_code': result.returncode,
                'elapsed_seconds': time.monotonic()-started,
                'stdout_sha256': phase2.sha(directory / f'{label}.stdout'),
                'stderr_sha256': phase2.sha(directory / f'{label}.stderr')}
        report['runs'].append(item)
        if result.returncode:
            raise RuntimeError(f'{directory.name}/{label} failed; see retained stderr')
        print(f'{directory.name}/{label}: completed', flush=True)

    try:
        version = subprocess.check_output([str(gmx), '--version'], env=env, text=True, stderr=subprocess.STDOUT, timeout=30)
        if 'GROMACS version:     2024.5' not in version or 'Precision:           double' not in version:
            raise ValueError('GROMACS version or precision differs')
        (output / 'gromacs-version.txt').write_text(version)
        dependencies = subprocess.check_output(['ldd', str(library)], env=env, text=True, timeout=30)
        (output / 'library-dependencies.txt').write_text(dependencies)
        if 'not found' in dependencies:
            raise ValueError('GROMACS shared library dependency missing')
        gro, crd = app.GromacsGroFile(str(coordinates)), app.AmberInpcrdFile(str(restart))
        gp = np.asarray(gro.positions.value_in_unit(unit.nanometer))
        ap = np.asarray(crd.positions.value_in_unit(unit.nanometer))
        gb = np.asarray(gro.getPeriodicBoxVectors().value_in_unit(unit.nanometer))
        ab = np.asarray(crd.boxVectors.value_in_unit(unit.nanometer))
        if gp.shape != (32512, 3) or ap.shape != gp.shape or gb.shape != (3, 3) or ab.shape != gb.shape:
            raise ValueError('source and Amber coordinate shapes differ')
        report['coordinate_max_difference_nm'] = float(np.max(np.abs(gp-ap)))
        report['cell_max_difference_nm'] = float(np.max(np.abs(gb-ab)))
        if max(report['coordinate_max_difference_nm'], report['cell_max_difference_nm']) > 1e-7:
            raise ValueError('source and Amber coordinates or cell differ')
        values = {}
        for name, spacing in (('coarse', '0.03'), ('fine', '0.025')):
            directory = output / name
            directory.mkdir()
            (directory / 'settings.mdp').write_text(original.MDP.format(spacing=spacing))
            (directory / 'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
            run([gmx, 'grompp', '-f', 'settings.mdp', '-c', coordinates, '-p', topology,
                 '-o', 'run.tpr', '-po', 'processed.mdp', '-pp', 'processed.top', '-maxwarn', '0'], directory, 'grompp')
            run([gmx, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-ntmpi', '1', '-ntomp', '1', '-nb', 'cpu', '-noconfout'], directory, 'mdrun')
            run([gmx, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-of', 'forces.xvg', '-xvg', 'none', '-fp'], directory, 'traj', '0\n')
            run([gmx, 'energy', '-f', 'run.edr', '-o', 'energy.xvg', '-xvg', 'none', '-dp'], directory, 'energy', 'Potential\n0\n')
            values[name] = original.gromacs_values(directory)
        run([binary, amber, restart, '1e-9'], output, 'gumol', timeout=600)
        gumol_energy, gumol_force = original.gumol_values(output / 'gumol.stdout')
        coarse_energy, coarse_force = values['coarse']
        fine_energy, fine_force = values['fine']
        report['energies_kj_mol'] = {'gumol': gumol_energy, 'reference_coarse': coarse_energy, 'reference_fine': fine_energy}
        report['energy_error'] = abs(gumol_energy-fine_energy)
        report['energy_limit'] = .01 + 1e-5 * abs(fine_energy)
        report['reference_energy_difference'] = abs(coarse_energy-fine_energy)
        report['reference_energy_limit'] = .001 + 1e-6 * abs(fine_energy)
        report['force'] = original.compare(gumol_force, fine_force, .01, 1e-4)
        report['reference_force'] = original.compare(coarse_force, fine_force, .001, 1e-5)
        report['reference_files_sha256'] = {f'{name}/{file}': phase2.sha(output / name / file)
            for name in ('coarse', 'fine') for file in ('settings.mdp', 'run.tpr', 'run.trr', 'forces.xvg', 'energy.xvg')}
        if any(phase2.sha(path) != digest for path, digest in pins.items()) or git('diff', '--binary') != diff or git('rev-parse', 'HEAD').decode().strip() != commit:
            raise ValueError('tracked source, pinned input or HEAD changed during run')
        passed = (report['energy_error'] <= report['energy_limit'] and
                  report['reference_energy_difference'] <= report['reference_energy_limit'] and
                  report['force']['components_over_limit'] == 0 and
                  report['reference_force']['components_over_limit'] == 0)
        report['status'] = 'fixed_state_comparison_passed' if passed else 'fixed_state_comparison_failed'
    except Exception as error:
        report['status'] = 'failed_or_incomplete'
        report['error'] = str(error)
    phase2.write_json(output / 'manifest.json', report)
    print(f"{report['status']}: {output / 'manifest.json'}")
    return 0 if report['status'] == 'fixed_state_comparison_passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
