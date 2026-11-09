#!/usr/bin/env python3
"""Compare full POPC molecular pressure to original-topology GROMACS virials."""
import json
from pathlib import Path

import numpy as np
from openmm import app, unit

import audit_popc_molecular_strain as images
import validate_popc_source_gromacs as base

ROOT, GATE = base.ROOT, base.GATE
STATE = ROOT/'dev_archive/generated/full-popc-gpu-pressure-water-followup-20261109/stdout.json'
GPU = GATE/'full-popc-gpu-pressure-water-followup-20261109.json'
PRIOR = GATE/'popc-source-gromacs-fine-followup.json'
PROTOCOL = GATE/'FULL_POPC_GROMACS_PERIODIC_READBACK_FOLLOWUP.md'
FIRST = GATE/'full-popc-gromacs-pressure-20261109.json'
MATCHED = GATE/'full-popc-gromacs-matched-pressure-20261109.json'
OUT = ROOT/'dev_archive/generated/full-popc-gromacs-periodic-pressure-20261109'
REPORT = GATE/'full-popc-gromacs-periodic-pressure-20261109.json'
BAR = 16.60538783


def main():
    if OUT.exists() or REPORT.exists():
        raise FileExistsError('refusing to overwrite a previous comparison')
    gpu, prior = json.loads(GPU.read_text()), json.loads(PRIOR.read_text())
    if (gpu['status'] != 'passed' or prior['status'] != 'passed' or
            json.loads(FIRST.read_text())['status'] != 'failed' or json.loads(MATCHED.read_text())['status'] != 'failed'):
        raise ValueError('required GPU and GROMACS comparisons have not passed')
    if base.sha(STATE) != gpu['run']['stdout_sha256']:
        raise ValueError('GPU state differs from prior report')
    for path in (base.TOP, base.GRO, base.GMX):
        if base.sha(path) != prior['input_sha256'][str(path)]:
            raise ValueError(f'GROMACS reference input changed: {path}')
    OUT.mkdir(parents=True)
    files = [Path(__file__).resolve(), Path(images.__file__).resolve(), Path(base.__file__).resolve(),
             PROTOCOL, FIRST, MATCHED, GATE/'FULL_POPC_GROMACS_MATCHED_STATE_FOLLOWUP.md',
             GATE/'FULL_POPC_GROMACS_PRESSURE_PROTOCOL.md', GPU, PRIOR,
             STATE, base.TOP, base.GRO, base.AMBER, base.GMX,
             base.GMXDIR/'libgromacs_d.so.9.0.0']
    pins = {str(path): base.sha(path) for path in files}
    report = {'schema_version': 1, 'status': 'failed', 'failure': None, 'input_sha256': pins,
              'meshes': {}, 'limits': {'absolute_bar': .1, 'relative': 1e-4,
                                       'reference_absolute_bar': .05, 'reference_relative': 5e-5}}
    try:
        state = json.loads(STATE.read_text())
        positions = np.asarray(state['positions_nm'], dtype=float)
        velocities = np.asarray(state['velocities_nm_ps'], dtype=float)
        box = np.asarray(state['initial_cell_nm'], dtype=float)
        pressure = np.asarray(state['pressure_bar'], dtype=float)
        original = app.GromacsGroFile(str(base.GRO))
        original_positions = np.asarray(original.positions.value_in_unit(unit.nanometer))
        original_box = np.asarray(original.getPeriodicBoxVectors().value_in_unit(unit.nanometer))
        if (positions.shape != (32512, 3) or velocities.shape != positions.shape or box.shape != (3,) or
                pressure.shape != (3,) or not np.isfinite(positions).all() or
                not np.isfinite(velocities).all() or not np.isfinite(pressure).all() or
                np.max(np.abs(np.diag(box)-original_box)) > 1e-7 or np.min(box) <= 2.):
            raise ValueError('saved state or source cell is invalid')
        top = app.AmberPrmtopFile(str(base.AMBER))
        whole, center, groups = images.molecule_images(top.topology, positions, box, state['molecules'])
        system = top.createSystem(nonbondedMethod=app.NoCutoff, constraints=None,
                                  rigidWater=False, removeCMMotion=False)
        masses = np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(len(positions))])
        if not np.isfinite(masses).all() or np.min(masses) <= 0:
            raise ValueError('invalid particle masses')
        momentum = np.zeros((state['molecules'], 3))
        group_mass = np.zeros(state['molecules'])
        np.add.at(momentum, groups, masses[:, None]*velocities)
        np.add.at(group_mass, groups, masses)
        kinetic = np.sum(momentum**2/group_mass[:, None], axis=0)
        volume = float(np.prod(box))
        report['state'] = {'molecules': state['molecules'], 'volume_nm3': volume,
                           'coordinate_max_error_nm': float(np.max(np.abs(positions-original_positions))),
                           'kinetic_kj_mol': kinetic.tolist(), 'gumol_pressure_bar': pressure.tolist()}
        def run(command, directory, label, answer=None):
            result = base.run(command, directory, label, answer)
            if result['exit_code'] != 0 or result['timed_out']:
                raise ValueError(f'{directory.name}/{label} failed: {(directory/f"{label}.stderr").read_text(errors="replace")[-1500:]}')
            return result

        (OUT/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
        report['template_run'] = run([base.GMX, 'editconf', '-f', base.GRO, '-o', OUT/'template.g96'], OUT, 'template')
        lines = (OUT/'template.g96').read_text().splitlines()
        start = lines.index('POSITION')+1
        stop = lines.index('END', start)
        if stop-start != len(positions) or any(len(row) < 24 for row in lines[start:stop]):
            raise ValueError('GROMACS template atom count differs')
        coords = [''.join(f'{float(x):15.9f}' for x in xyz) for xyz in positions]
        if any(len(row) != 45 for row in coords):
            raise ValueError('coordinates do not fit fixed-width G96 format')
        formatted = ['TITLE', 'Projected POPC diagnostic state', 'END', 'POSITION']
        formatted.extend(lines[start+i][:24]+coords[i] for i in range(len(positions)))
        formatted.extend(['END', 'BOX', ''.join(f'{float(x):15.9f}' for x in box), 'END'])
        (OUT/'state.g96').write_text('\n'.join(formatted)+'\n')
        for name, spacing in (('coarse', '0.03'), ('fine', '0.025')):
            directory = OUT/name
            directory.mkdir()
            (directory/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
            (directory/'settings.mdp').write_text(base.MDP.format(spacing=spacing))
            runs = []
            commands = [
                ('grompp', [base.GMX, 'grompp', '-f', 'settings.mdp', '-c', OUT/'state.g96',
                            '-p', base.TOP, '-o', 'run.tpr', '-po', 'processed.mdp', '-pp', 'processed.top', '-maxwarn', '0'], None),
                ('mdrun', [base.GMX, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-ntmpi', '1', '-ntomp', '1', '-nb', 'cpu', '-noconfout'], None),
                ('forces', [base.GMX, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-of', 'forces.xvg', '-xvg', 'none', '-fp'], '0\n'),
                ('positions', [base.GMX, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-ox', 'positions.xvg', '-xvg', 'none', '-fp'], '0\n'),
                ('energy', [base.GMX, 'energy', '-f', 'run.edr', '-o', 'energy.xvg', '-xvg', 'none', '-dp'], 'Potential\n0\n'),
                ('virial', [base.GMX, 'energy', '-f', 'run.edr', '-o', 'virial.xvg', '-xvg', 'none', '-dp'], 'Vir-XX\nVir-YY\nVir-ZZ\n0\n'),
            ]
            for label, command, answer in commands:
                runs.append(run(command, directory, label, answer))
            saved = np.loadtxt(directory/'positions.xvg')
            if saved.shape != (1+3*len(positions),) or not np.isfinite(saved).all():
                raise ValueError('GROMACS coordinate read-back has incorrect shape or nonfinite values')
            differences = saved[1:].reshape((-1, 3))-positions
            raw_readback = float(np.max(np.abs(differences)))
            wrapped_atoms = int(np.sum(np.any(np.abs(differences) > 1e-7, axis=1)))
            differences -= box*np.rint(differences/box)
            max_readback = float(np.max(np.abs(differences)))
            if max_readback > 1e-7:
                raise ValueError(f'GROMACS coordinate read-back differs by {max_readback} nm')
            raw = np.loadtxt(directory/'virial.xvg')
            if raw.shape != (4,) or not np.isfinite(raw).all():
                raise ValueError('GROMACS virial output has wrong shape or nonfinite data')
            _, forces = base.gromacs_values(directory)
            correction = np.sum(forces*(whole-center), axis=0)
            atomic = -2*raw[1:]
            molecular_pressure = (atomic-correction+kinetic)/volume*BAR
            negative = (atomic+kinetic)/volume*BAR
            report['meshes'][name] = {'runs': runs, 'coordinate_readback_max_error_nm': max_readback,
                                       'coordinate_readback_raw_max_error_nm': raw_readback,
                                       'wrapped_atoms': wrapped_atoms,
                                       'gromacs_virial_kj_mol': raw[1:].tolist(),
                                       'centroid_correction_kj_mol': correction.tolist(),
                                       'reference_pressure_bar': molecular_pressure.tolist(),
                                       'without_centroid_pressure_bar': negative.tolist(),
                                       'output_sha256': {str(directory/file): base.sha(directory/file)
                                                         for file in ('run.tpr', 'run.trr', 'run.edr', 'forces.xvg',
                                                                      'positions.xvg', 'energy.xvg', 'virial.xvg')}}
        coarse = np.asarray(report['meshes']['coarse']['reference_pressure_bar'])
        fine = np.asarray(report['meshes']['fine']['reference_pressure_bar'])
        error, limit = np.abs(pressure-fine), .1+1e-4*np.abs(fine)
        convergence, convergence_limit = np.abs(coarse-fine), .05+5e-5*np.abs(fine)
        control = np.abs(np.asarray(report['meshes']['fine']['without_centroid_pressure_bar'])-fine)
        report['comparison'] = {'absolute_error_bar': error.tolist(), 'limit_bar': limit.tolist(),
                                'reference_difference_bar': convergence.tolist(),
                                'reference_limit_bar': convergence_limit.tolist(),
                                'negative_control_difference_bar': control.tolist()}
        if any(base.sha(path) != pins[str(path)] for path in files):
            raise ValueError('input changed during comparison')
        if not (np.all(error <= limit) and np.all(convergence <= convergence_limit) and np.max(control) >= .1):
            raise ValueError('pressure, reference convergence or negative-control limit failed')
        report['status'] = 'passed'
    except Exception as error:
        report['failure'] = {'type': type(error).__name__, 'message': str(error)}
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k: report.get(k) for k in ('status', 'failure', 'state', 'meshes', 'comparison')}))
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
