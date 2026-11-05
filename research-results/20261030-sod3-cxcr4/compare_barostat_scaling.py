#!/usr/bin/env python3
"""Compare the predeclared force-free Berendsen scaling diagnostic.

This is not a membrane, constraint, thermostat or production validation.
See docs/BERENDSEN_SCALING_AUDIT.md before interpreting the result.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(args, cwd, stdin=None):
    result = subprocess.run(args, cwd=cwd, input=stdin, text=True, capture_output=True, timeout=120)
    if result.returncode:
        raise RuntimeError(f"command failed: {args}\n{result.stdout[-3000:]}\n{result.stderr[-3000:]}")
    return result


def values(path):
    return [[float(x) for x in line.split()] for line in path.read_text().splitlines()
            if line and not line.startswith(('#', '@'))]


def first_scale(rows, base):
    for row in rows:
        scales = [x / base for x in row[1:4]]
        if any(abs(x - 1.0) > 1e-9 for x in scales):
            return {"label": row[0], "scale": scales}
    raise ValueError("no non-identity box scale found")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gmx', type=Path, required=True)
    parser.add_argument('--gumol', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--reference-linear-only', action='store_true',
                        help='run the post hoc experimental-mode regression')
    args = parser.parse_args()
    gmx, gumol = str(args.gmx.resolve()), str(args.gumol.resolve())
    args.output_dir.mkdir(parents=True, exist_ok=False)
    root = args.output_dir.resolve()
    gmx_version = run([gmx, '--version'], root).stdout
    executable = next(line.split(':', 1)[1].strip() for line in gmx_version.splitlines()
                      if line.startswith('Executable:'))
    if 'Precision:           double' not in gmx_version:
        raise ValueError('double precision GROMACS required')
    top = """[ defaults ]
1 1 no 1 1
[ atomtypes ]
Ar 39.948 0 A 0 0
[ moleculetype ]
ARG 1
[ atoms ]
1 Ar 1 ARG Ar 1 0 39.948
[ system ]
Static single atom
[ molecules ]
ARG 1
"""
    gro = ('Static single atom\n    1\n'
           + f"{1:5d}{'ARG':<5}{'Ar':>5}{1:5d}{1.:8.3f}{1.:8.3f}{1.:8.3f}"
             f"{0.:8.4f}{0.:8.4f}{0.:8.4f}\n"
           + '   4.00000   4.00000   4.00000\n')
    (root / 'system.top').write_text(top)
    (root / 'system.gro').write_text(gro)
    (root / 'system.xyz').write_text('1\nforce-free atom\nAr 10.0 10.0 10.0\n')
    results = []
    for dt_fs in (1, 2):
        couplings = ('semiisotropic-reference-linear',) if args.reference_linear_only else ('isotropic', 'semiisotropic')
        for coupling in couplings:
            case = root / f'{dt_fs}fs-{coupling}'
            case.mkdir()
            gmx_coupling = 'isotropic' if coupling == 'isotropic' else 'semiisotropic'
            compressibility = '0.01' if gmx_coupling == 'isotropic' else '0.01 0.01'
            reference = '100' if gmx_coupling == 'isotropic' else '100 100'
            mdp = f"""integrator = md-vv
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
pcoupltype = {gmx_coupling}
nstpcouple = 1
tau-p = 1
compressibility = {compressibility}
ref-p = {reference}
nstenergy = 1
nstcalcenergy = 1
nstlog = 1
nstxout = 1
nstvout = 1
gen-vel = no
"""
            (case / 'input.mdp').write_text(mdp)
            result = run([gmx, 'grompp', '-f', 'input.mdp', '-c', str(root / 'system.gro'),
                          '-p', str(root / 'system.top'), '-o', 'run.tpr', '-po', 'processed.mdp',
                          '-maxwarn', '1'], case)
            if result.stderr.count('WARNING 1 ') != 1 or 'The Berendsen barostat does not generate any strictly correct ensemble' not in result.stderr:
                raise ValueError(f'unexpected GROMACS warnings: {result.stderr}')
            (case / 'grompp.stderr').write_text(result.stderr)
            result = run([gmx, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-nt', '1'], case)
            (case / 'mdrun.stderr').write_text(result.stderr)
            box_result = run([gmx, 'energy', '-f', 'run.edr', '-o', 'box.xvg', '-xvg', 'none', '-dp'], case,
                             'Box-X\nBox-Y\nBox-Z\n0\n')
            statistics = [line.split()[0] for line in box_result.stdout.splitlines()
                          if line.split() and line.split()[0] in ('Box-X', 'Box-Y', 'Box-Z')]
            if statistics != ['Box-X', 'Box-Y', 'Box-Z']:
                raise ValueError(f'unexpected GROMACS box column order: {statistics}')
            run([gmx, 'energy', '-f', 'run.edr', '-o', 'pressure.xvg', '-xvg', 'none', '-dp'], case,
                'Pressure\n0\n')
            run([gmx, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-ov', 'vel.xvg', '-xvg', 'none', '-fp'],
                case, '0\n')
            gmx_rows, gmx_pressure = values(case / 'box.xvg'), values(case / 'pressure.xvg')
            velocities = values(case / 'vel.xvg')
            if not gmx_rows or any(len(row) != 4 for row in gmx_rows):
                raise ValueError('unexpected GROMACS energy columns')
            if (len(gmx_pressure) != len(gmx_rows)
                    or any(len(p) != 2 or abs(p[0] - row[0]) > 1e-10 or abs(p[1]) > 1e-8
                           for p, row in zip(gmx_pressure, gmx_rows))):
                raise ValueError('nonzero GROMACS pressure')
            if not velocities or any(abs(x) > 1e-12 for row in velocities for x in row[1:]):
                raise ValueError('GROMACS atom is not stationary')
            kind = 'BerendsenBarostat' if coupling == 'isotropic' else 'AnisoBerendsenBarostat'
            extra = '' if coupling == 'isotropic' else ', coupling = "semi-isotropic"'
            if args.reference_linear_only:
                extra += ', scaling = "reference-linear"'
            config = f'''[input]
version = 1
[[systems]]
file = "{root / 'system.xyz'}"
cell = 40
[[simulations]]
nsteps = 4
outputs = [{{type = "Cell", file = "cell.txt"}}, {{type = "Custom", file = "pressure.txt", template = "{{pressure / bar}} {{vx[0]}} {{vy[0]}} {{vz[0]}}"}}]
[simulations.propagator]
type = "MolecularDynamics"
timestep = "{dt_fs} fs"
integrator = {{type = "{kind}", pressure = "100 bar", timestep = {1000 // dt_fs}, compressibility = "0.01 bar^-1"{extra}}}
'''
            (case / 'input.toml').write_text(config)
            result = run([gumol, '--output-format', 'json', 'input.toml'], case)
            status = json.loads(result.stdout)
            if status.get('status') != 'ok' or status.get('completed_steps') != 4:
                raise ValueError(f'unexpected Gumol status {status}')
            (case / 'gumol.stdout.json').write_text(result.stdout)
            (case / 'gumol.stderr').write_text(result.stderr)
            gumol_rows = values(case / 'cell.txt')
            pressure = values(case / 'pressure.txt')
            if (len(gumol_rows) != 4 or len(pressure) != 4
                    or any(len(row) != 4 or abs(row[0]) > 1e-8 or any(abs(x) > 1e-12 for x in row[1:])
                           for row in pressure)):
                raise ValueError('nonzero Gumol pressure or velocity')
            g_scale, u_scale = first_scale(gmx_rows, 4.0), first_scale(gumol_rows, 40.0)
            analytic = 1.0 - (dt_fs / 1000.0) / 3.0 * 0.01 * 100.0
            diffs = [abs(a - b) for a, b in zip(g_scale['scale'], u_scale['scale'])]
            results.append({'dt_fs': dt_fs, 'coupling': coupling,
                            'gromacs_box_rows_nm': gmx_rows, 'gumol_box_rows_angstrom': gumol_rows,
                            'gromacs_pressure_rows_bar': gmx_pressure,
                            'gromacs_velocity_rows_nm_ps': velocities,
                            'gumol_pressure_velocity_rows': pressure,
                            'mdp': mdp, 'gumol_input': config,
                            'input_hashes': {p.name: digest(p) for p in (case / 'input.mdp', case / 'input.toml')},
                            'gromacs_first_scale': g_scale, 'gumol_first_scale': u_scale,
                            'analytic_first_order_scale': analytic,
                            'max_scale_difference': max(diffs),
                            'within_prespecified_limit': max(diffs) <= 2e-5})
    report = {'scope': ('post hoc experimental-mode regression; not production validation'
                        if args.reference_linear_only else 'force-free one-atom diagnostic; not production validation'),
              'limit': 2e-5, 'gromacs_version': gmx_version,
              'gromacs_binary_sha256': digest(Path(executable)),
              'gumol_binary_sha256': digest(Path(gumol)),
              'protocol_sha256': digest(Path(__file__).resolve().parent / 'gates/20261105/final-push/barostat-scaling-protocol.md'),
              'script_sha256': digest(Path(__file__).resolve()),
              'inputs_sha256': {p.name: digest(p) for p in (root / 'system.top', root / 'system.gro', root / 'system.xyz')},
              'cases': results}
    (root / 'summary.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    print(json.dumps({'limit': report['limit'], 'cases': [
        {k: case[k] for k in ('dt_fs', 'coupling', 'gromacs_first_scale', 'gumol_first_scale',
                               'analytic_first_order_scale', 'max_scale_difference', 'within_prespecified_limit')}
        for case in results]}, indent=2))
    if not all(case['within_prespecified_limit'] for case in results):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
