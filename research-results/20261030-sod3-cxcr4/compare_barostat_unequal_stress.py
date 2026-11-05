#!/usr/bin/env python3
"""Run the prespecified one-atom unequal-stress scaling diagnostic."""

import argparse
import json
from pathlib import Path

from compare_barostat_scaling import digest, first_scale, run, values

ROOT = Path(__file__).resolve().parent
PROTOCOL = ROOT / 'gates/20261105/final-push/barostat-unequal-stress-protocol.md'


def energy(gmx, case, target, names):
    result = run([gmx, 'energy', '-f', 'run.edr', '-o', target, '-xvg', 'none', '-dp'],
                 case, '\n'.join(names) + '\n0\n')
    statistics = [line.split()[0] for line in result.stdout.splitlines()
                  if line.split() and line.split()[0] in names]
    if statistics != names:
        raise ValueError(f'unexpected GROMACS column order: {statistics}')
    return values(case / target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gmx', type=Path, required=True)
    parser.add_argument('--gumol', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    gmx, gumol = str(args.gmx.resolve()), str(args.gumol.resolve())
    args.output_dir.mkdir(parents=True, exist_ok=False)
    root = args.output_dir.resolve()
    version = run([gmx, '--version'], root).stdout
    executable = next(line.split(':', 1)[1].strip() for line in version.splitlines()
                      if line.startswith('Executable:'))
    if 'Precision:           double' not in version:
        raise ValueError('double precision GROMACS required')
    (root / 'system.top').write_text('''[ defaults ]
1 1 no 1 1
[ atomtypes ]
Ar 39.948 0 A 0 0
[ moleculetype ]
ARG 1
[ atoms ]
1 Ar 1 ARG Ar 1 0 39.948
[ system ]
Unequal stress single atom
[ molecules ]
ARG 1
''')
    gro = ('Unequal stress single atom\n    1\n'
           + f"{1:5d}{'ARG':<5}{'Ar':>5}{1:5d}{1.:8.3f}{1.:8.3f}{1.:8.3f}"
             f"{3.:8.4f}{0.:8.4f}{0.:8.4f}\n"
           + '   4.00000   4.00000   4.00000\n')
    (root / 'system.gro').write_text(gro)
    cases = []
    for dt_fs in (1, 2):
        case = root / f'{dt_fs}fs'
        case.mkdir()
        mdp = f'''integrator = md-vv
dt = {dt_fs / 1000}
nsteps = 4
cutoff-scheme = Verlet
nstlist = 1
rlist = 1
coulombtype = Cut-off
rcoulomb = 1
vdwtype = Cut-off
rvdw = 1
pbc = xyz
constraints = none
comm-mode = none
tcoupl = no
pcoupl = Berendsen
pcoupltype = semiisotropic
nstpcouple = 1
tau-p = 1
compressibility = 0.01 0.01
ref-p = 100 100
nstenergy = 1
nstcalcenergy = 1
nstlog = 1
nstxout = 1
nstvout = 1
nstfout = 1
gen-vel = no
'''
        (case / 'input.mdp').write_text(mdp)
        setup = run([gmx, 'grompp', '-f', 'input.mdp', '-c', str(root / 'system.gro'),
                     '-p', str(root / 'system.top'), '-o', 'run.tpr', '-po', 'processed.mdp',
                     '-maxwarn', '1'], case)
        if setup.stderr.count('WARNING 1 ') != 1 or 'The Berendsen barostat does not generate any strictly correct ensemble' not in setup.stderr:
            raise ValueError(f'unexpected preprocessing warning: {setup.stderr}')
        (case / 'grompp.stderr').write_text(setup.stderr)
        result = run([gmx, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-nt', '1'], case)
        (case / 'mdrun.stderr').write_text(result.stderr)
        box = energy(gmx, case, 'box.xvg', ['Box-X', 'Box-Y', 'Box-Z'])
        stress = energy(gmx, case, 'stress.xvg', ['Pres-XX', 'Pres-YY', 'Pres-ZZ'])
        run([gmx, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-ov', 'vel.xvg', '-of', 'force.xvg',
             '-xvg', 'none', '-fp'], case, '0\n')
        velocity, force = values(case / 'vel.xvg'), values(case / 'force.xvg')
        if any(len(row) != 4 for rows in (box, stress, velocity, force) for row in rows):
            raise ValueError('unexpected GROMACS column count')
        if not (len(box) == len(stress) == len(velocity) == len(force) == 5):
            raise ValueError('unexpected GROMACS frame count')
        if any(abs(row[0] - box[i][0]) > 1e-10 for rows in (stress, velocity, force)
               for i, row in enumerate(rows)):
            raise ValueError('GROMACS timestamps do not match')
        if any(abs(x) > 1e-12 for row in force for x in row[1:]):
            raise ValueError('unexpected GROMACS forces')
        config = f'''[input]
version = 1
[[systems]]
file = "{root / 'system.gro'}"
[[simulations]]
nsteps = 4
outputs = [{{type = "Cell", file = "cell.txt"}}, {{type = "Forces", file = "forces.txt"}}, {{type = "Custom", file = "state.txt", template = "{{stress.xx / bar}} {{stress.yy / bar}} {{stress.zz / bar}} {{vx[0]}} {{vy[0]}} {{vz[0]}}"}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "{dt_fs} fs"
integrator = {{type = "AnisoBerendsenBarostat", pressure = "100 bar", timestep = {1000 // dt_fs}, compressibility = "0.01 bar^-1", coupling = "semi-isotropic", scaling = "reference-linear"}}
'''
        (case / 'input.toml').write_text(config)
        result = run([gumol, '--output-format', 'json', 'input.toml'], case)
        status = json.loads(result.stdout)
        if status.get('status') != 'ok' or status.get('completed_steps') != 4:
            raise ValueError(f'unexpected Gumol status: {status}')
        (case / 'gumol.stdout.json').write_text(result.stdout)
        (case / 'gumol.stderr').write_text(result.stderr)
        gumol_box, state = values(case / 'cell.txt'), values(case / 'state.txt')
        if len(gumol_box) != 4 or len(state) != 4 or any(len(row) != 6 for row in state):
            raise ValueError('unexpected Gumol output shape')
        force_lines = (case / 'forces.txt').read_text().splitlines()
        if len(force_lines) != 12 or any(force_lines[i] != '1' for i in range(0, 12, 3)):
            raise ValueError('unexpected Gumol force output')
        if any(abs(float(value)) > 1e-12 for i in range(2, 12, 3)
               for value in force_lines[i].split()[1:]):
            raise ValueError('unexpected Gumol forces')
        g_scale, u_scale = first_scale(box, 4.0), first_scale(gumol_box, 40.0)
        stress_difference = max(abs(a - b) for a, b in zip(stress[0][1:], state[0][:3]))
        velocity_difference = max(abs(a - 100 * b) for a, b in zip(velocity[0][1:], state[0][3:]))
        velocity_target_difference = max(abs(a - b) for a, b in zip(velocity[0][1:], [3.0, 0.0, 0.0]))
        max_scale_difference = max(abs(a - b) for a, b in zip(g_scale['scale'], u_scale['scale']))
        anisotropy = abs(g_scale['scale'][0] - g_scale['scale'][2])
        checks = {
            'initial_stress_within_0_05_bar': stress_difference <= 0.05,
            'initial_x_stress_above_10_bar': stress[0][1] > 10,
            'initial_yz_stress_within_1e_8_bar': max(abs(x) for x in stress[0][2:]) <= 1e-8,
            'initial_velocities_agree_within_1e_8_nm_ps': velocity_difference <= 1e-8 and velocity_target_difference <= 1e-8,
            'first_scale_within_2e_5': max_scale_difference <= 2e-5,
            'reference_scale_anisotropy_at_least_1e_5': anisotropy >= 1e-5,
        }
        cases.append({'dt_fs': dt_fs, 'gromacs_box_rows_nm': box, 'gromacs_stress_rows_bar': stress,
                      'gromacs_velocities_nm_ps': velocity, 'gumol_box_rows_angstrom': gumol_box,
                      'gumol_stress_bar_and_velocities_angstrom_fs': state,
                      'gromacs_first_scale': g_scale, 'gumol_first_scale': u_scale,
                      'max_initial_stress_difference_bar': stress_difference,
                      'max_initial_velocity_difference_nm_ps': velocity_difference,
                      'max_first_scale_difference': max_scale_difference,
                      'reference_first_scale_anisotropy': anisotropy, 'checks': checks,
                      'mdp': mdp, 'gumol_input': config,
                      'input_hashes': {p.name: digest(p) for p in (case / 'input.mdp', case / 'input.toml')}})
    report = {'scope': 'synthetic one-atom unequal-stress diagnostic; not production validation',
              'protocol_sha256': digest(PROTOCOL), 'script_sha256': digest(Path(__file__).resolve()),
              'helper_script_sha256': digest(ROOT / 'compare_barostat_scaling.py'),
              'gromacs_version': version, 'gromacs_binary_sha256': digest(Path(executable)),
              'gumol_binary_sha256': digest(Path(gumol)),
              'inputs_sha256': {p.name: digest(p) for p in (root / 'system.top', root / 'system.gro')},
              'cases': cases}
    (root / 'summary.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    print(json.dumps({'cases': [{k: c[k] for k in ('dt_fs', 'gromacs_first_scale', 'gumol_first_scale',
                        'max_initial_stress_difference_bar', 'max_first_scale_difference', 'checks')}
                       for c in cases]}, indent=2))
    if not all(all(case['checks'].values()) for case in cases):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
