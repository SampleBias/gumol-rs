#!/usr/bin/env python3
"""Repeat independent full-POPC GROMACS calculations with finer meshes."""
import json
from pathlib import Path

import validate_popc_source_gromacs as base

GATE, ROOT = base.GATE, base.ROOT
OUT = ROOT/'dev_archive/generated/popc-source-gromacs-fine-followup-20261108'
REPORT = GATE/'popc-source-gromacs-fine-followup.json'
PRIOR = GATE/'popc-source-gromacs-residue-followup.json'
OLD = ROOT/'dev_archive/generated/popc-source-gromacs-residue-followup-20261108'
PROTOCOL = GATE/'POPC_GROMACS_FINE_MESH_PROTOCOL.md'


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite previous result')
    prior = json.loads(PRIOR.read_text())
    if prior['status'] != 'failed' or prior['failure'] is not None or prior['reference_force']['components_over_limit'] != 400:
        raise ValueError('expected initial numerical convergence failure')
    for name, digest in prior['input_sha256'].items():
        if base.sha(Path(name)) != digest:
            raise ValueError(f'prior input changed: {name}')
    for name, digest in prior['output_sha256'].items():
        if base.sha(Path(name)) != digest:
            raise ValueError(f'prior raw output changed: {name}')
    OUT.mkdir(parents=True)
    files = [Path(__file__).resolve(), PROTOCOL, PRIOR, Path(base.__file__).resolve(), base.GMX,
             base.GMXDIR/'libgromacs_d.so.9.0.0', base.TOP, base.GRO, OLD/'gumol.stdout',
             OLD/'missing_pairs/forces.xvg', OLD/'missing_pairs/energy.xvg']
    pins = {str(p): base.sha(p) for p in files}
    report = {'schema_version': 1, 'status': 'incomplete', 'input_sha256': pins,
              'runs': [], 'failure': None}
    try:
        values = {}
        for name, spacing in (('coarse', '0.03'), ('fine', '0.025')):
            directory = OUT/name
            directory.mkdir()
            (directory/'settings.mdp').write_text(base.MDP.format(spacing=spacing))
            (directory/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
            commands = [
                ('grompp', [base.GMX, 'grompp', '-f', 'settings.mdp', '-c', base.GRO, '-p', base.TOP,
                            '-o', 'run.tpr', '-po', 'processed.mdp', '-pp', 'processed.top', '-maxwarn', '0'], None),
                ('mdrun', [base.GMX, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-ntmpi', '1', '-ntomp', '1', '-nb', 'cpu', '-noconfout'], None),
                ('traj', [base.GMX, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-of', 'forces.xvg', '-xvg', 'none', '-fp'], '0\n'),
                ('energy', [base.GMX, 'energy', '-f', 'run.edr', '-o', 'energy.xvg', '-xvg', 'none', '-dp'], 'Potential\n0\n')]
            for label, command, answer in commands:
                result = base.run(command, directory, label, answer)
                report['runs'].append(result)
                print(json.dumps({'case': name, 'step': label, 'exit': result['exit_code'],
                                  'seconds': result['wall_seconds']}), flush=True)
                if result['exit_code'] != 0 or result['timed_out']:
                    raise RuntimeError(f'{name}/{label} failed: {(directory/f"{label}.stderr").read_text(errors="replace")[-2500:]}')
            values[name] = base.gromacs_values(directory)
        gumol_energy, gumol_force = base.gumol_values(OLD/'gumol.stdout')
        coarse_energy, coarse_force = values['coarse']
        fine_energy, fine_force = values['fine']
        _, bad_force = base.gromacs_values(OLD/'missing_pairs')
        report['energies_kj_mol'] = {'gumol': gumol_energy, 'reference_coarse': coarse_energy, 'reference_fine': fine_energy}
        report['energy_error'] = abs(gumol_energy-fine_energy)
        report['energy_limit'] = .01+1e-5*abs(fine_energy)
        report['reference_energy_difference'] = abs(coarse_energy-fine_energy)
        report['reference_energy_limit'] = .001+1e-6*abs(fine_energy)
        report['force'] = base.compare(gumol_force, fine_force, .01, 1e-4)
        report['reference_force'] = base.compare(coarse_force, fine_force, .001, 1e-5)
        report['missing_pairs_control'] = base.compare(bad_force, fine_force, .01, 1e-4)
        passed = (report['energy_error'] <= report['energy_limit'] and
                  report['reference_energy_difference'] <= report['reference_energy_limit'] and
                  report['force']['components_over_limit'] == 0 and
                  report['reference_force']['components_over_limit'] == 0 and
                  report['missing_pairs_control']['components_over_limit'] > 0)
        if any(base.sha(path) != pins[str(path)] for path in files):
            raise ValueError('inputs changed during calculation')
        report['status'] = 'passed' if passed else 'failed'
    except Exception as error:
        report['status'] = 'failed'
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    report['output_sha256'] = {str(p): base.sha(p) for p in OUT.rglob('*') if p.is_file()}
    with REPORT.open('x') as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'energies_kj_mol', 'energy_error',
          'energy_limit', 'force', 'reference_force', 'missing_pairs_control')}, indent=2))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
