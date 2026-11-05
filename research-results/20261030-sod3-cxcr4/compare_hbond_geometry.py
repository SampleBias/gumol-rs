#!/usr/bin/env python3
"""Compare a force-free Gumol triplet with GROMACS distance and angle tools."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile


def run(command, cwd, stdin=None):
    return subprocess.run(command, cwd=cwd, input=stdin, text=True, capture_output=True, check=True)


def atom(residue, name, number, x_nm, vx_nm_ps):
    return (f'{residue:5d}{"MOL":<5}{name:>5}{number:5d}'
            f'{x_nm:8.3f}{1.:8.3f}{1.:8.3f}{vx_nm_ps:8.4f}{0.:8.4f}{0.:8.4f}\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gumol', type=Path, required=True)
    parser.add_argument('--gmx', type=Path, required=True)
    args = parser.parse_args()
    gumol = str(args.gumol.resolve(strict=True))
    gmx = str(args.gmx.resolve(strict=True))
    with tempfile.TemporaryDirectory(prefix='gumol-hbond-reference-') as temporary:
        root = Path(temporary)
        (root / 'input.gro').write_text(
            'force-free triplet\n    3\n' + atom(1, 'O', 1, 1.0, 0.0)
            + atom(1, 'H', 2, 1.1, 0.0) + atom(2, 'O', 3, 1.26, 40.0)
            + '   4.00000   4.00000   4.00000\n'
        )
        (root / 'selection.toml').write_text("""timestep='1 fs'
block='2 fs'
[[observable]]
name='bond'
kind='hbond_occupancy'
donor=0
hydrogen=1
acceptor=2
[[observable]]
name='distance'
kind='distance'
first=0
second=2
""")
        (root / 'input.toml').write_text("""[input]
version=1
[[systems]]
file='input.gro'
guess_bonds=true
[[simulations]]
nsteps=6
outputs=[{type='Analysis',file='analysis.dat',selections='selection.toml',frequency=1},
         {type='Trajectory',file='trajectory.gro',frequency=1}]
[simulations.propagator]
type='MolecularDynamics'
timestep='1 fs'
integrator={type='VelocityVerlet'}
""")
        (root / 'index.ndx').write_text('[ triplet ]\n1 2 3\n')
        run([gumol, '--output-format', 'json', 'input.toml'], root)
        run([gmx, 'angle', '-f', 'trajectory.gro', '-n', 'index.ndx', '-ov', 'angle.xvg',
             '-od', 'distribution.xvg', '-xvg', 'none'], root, '0\n')
        run([gmx, 'distance', '-f', 'trajectory.gro', '-s', 'input.gro', '-select',
             'atomnr 1 3', '-oall', 'distance.xvg', '-xvg', 'none'], root)
        report = (root / 'analysis.dat').read_text().splitlines()
        rows = []
        for line in report:
            if line.startswith('# blocks') or line.startswith('# hbond_occupancy bond '):
                break
            if line and not line.startswith('#'):
                rows.append([float(value) for value in line.split()])
        angle_rows = [[float(value) for value in line.split()] for line in (root / 'angle.xvg').read_text().splitlines()]
        angles = [row[1] for row in angle_rows]
        distances = [10 * float(line.split()[1]) for line in (root / 'distance.xvg').read_text().splitlines()]
        if not (len(rows) == len(angles) == len(distances) == 6):
            raise ValueError('unexpected frame count')
        if any(row[0] != 0 for row in angle_rows):
            raise ValueError('GRO frame times no longer match this documented probe')
        presence = [int(distance <= 3.5 and abs(angle) >= 120) for distance, angle in zip(distances, angles)]
        actual = [int(row[2]) for row in rows]
        if presence != actual or any(abs(row[3] - ref) > 0.006 for row, ref in zip(rows, distances)):
            raise ValueError('Gumol and reference geometry disagree')
        timestamp_checks = {'gro': 'six frames read at time zero'}
        original_config = (root / 'input.toml').read_text()
        for extension in ('xtc', 'trr'):
            config = root / f'input-{extension}.toml'
            config.write_text(original_config.replace('trajectory.gro', f'trajectory.{extension}'))
            run([gumol, '--output-format', 'json', str(config)], root)
            checked = run([gmx, 'check', '-f', f'trajectory.{extension}'], root)
            if not re.search(r'(?m)^Time\s+6\s+0(?:\.0+)?\s*$', checked.stdout + checked.stderr):
                raise ValueError(f'unexpected {extension} timing result')
            timestamp_checks[extension] = 'six frames, zero timestep reported by gmx check'
        print(json.dumps({
            'scope': 'force-free collinear three-atom toy, no periodic crossing; GRO frame order used',
            'gumol_binary_sha256': hashlib.sha256(Path(gumol).read_bytes()).hexdigest(),
            'gromacs_binary_sha256': hashlib.sha256(Path(gmx).read_bytes()).hexdigest(),
            'gumol_presence': actual,
            'gromacs_distances_angstrom': distances,
            'gromacs_angles_degrees_signed': angles,
            'gromacs_derived_presence': presence,
            'trajectory_time_limitation': timestamp_checks,
        }, indent=2))


if __name__ == '__main__':
    main()
