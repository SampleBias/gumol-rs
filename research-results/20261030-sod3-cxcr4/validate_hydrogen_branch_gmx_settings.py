#!/usr/bin/env python3
"""Compare the experimental Gumol barostat with double-precision GROMACS."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

import fullstep_pressure_reference as prior
import validate_coupled_constraint_pressure as coupled

ROOT, GATE = coupled.ROOT, coupled.GATE
PROTOCOL = GATE/'HYDROGEN_BRANCH_GMX_PRESSURE_PROTOCOL.md'
FOLLOWUP = GATE/'HYDROGEN_BRANCH_GMX_RUNTIME_FOLLOWUP.md'
FIRST_REPORT = GATE/'hydrogen-branch-gmx-pressure.json'
PRIOR_REPORT = GATE/'hydrogen-branch-gmx-runtime.json'
SETTINGS_PROTOCOL = GATE/'HYDROGEN_BRANCH_GMX_SETTINGS_AUDIT_PROTOCOL.md'
REPORT = GATE/'hydrogen-branch-gmx-settings.json'
EXAMPLE = ROOT/'examples/phase2_hydrogen_branch_pressure.rs'
BINARY = ROOT/'target/debug/examples/phase2_hydrogen_branch_pressure'
ARCHIVE = ROOT/'dev_archive/generated/elongated-ewald-projection-20261108/binaries'
GMX = ARCHIVE/'gmx_d'
LIBRARY = ARCHIVE/'libgromacs_d.so.9.0.0'
LIMITS = {'position_nm': 1e-6, 'velocity_nm_ps': 1e-4, 'force_kj_mol_nm': 1e-5,
          'box_nm': 1e-6, 'pressure_bar': .005}
RESIDUE_TYPES = 'BRN Other\nSLT Other\n'
TOPOLOGY = '''[ defaults ]
1 2 no 1.0 1.0
[ atomtypes ]
CT 12.0 0.0 A 0.30 0.40
HT 1.0 0.0 A 0.10 0.00
XX 12.0 0.0 A 0.30 0.40
[ moleculetype ]
BRANCH 3
[ atoms ]
1 CT 1 BRN C 1 0.0 12.0
2 HT 1 BRN H1 1 0.0 1.0
3 HT 1 BRN H2 1 0.0 1.0
4 HT 1 BRN H3 1 0.0 1.0
[ constraints ]
1 2 1 0.109
1 3 1 0.109
1 4 1 0.109
[ moleculetype ]
SOLUTE 1
[ atoms ]
1 XX 1 SLT X 1 0.0 12.0
[ system ]
Hydrogen branch and LJ particle
[ molecules ]
BRANCH 1
SOLUTE 1
'''


def fixture(cell):
    box = prior.CELLS[cell]
    center = np.array([box[0]-.04, .31*box[1], .45*box[2]])
    length = .109
    offsets = np.array([[0., 0., 0.], [length, 0., 0.],
                        [-length/3, length*math.sqrt(8.)/3, 0.],
                        [-length/3, -length*math.sqrt(2.)/3, length*math.sqrt(6.)/3],
                        [.36, 0., 0.]])
    velocities = [[.19, .04, -.08], [.07, -.11, .03], [-.15, .06, .11],
                  [.04, -.08, -.02], [.03, .02, -.04]]
    lines = ['Hydrogen branch and interacting particle', '5']
    for i, (offset, velocity) in enumerate(zip(offsets, velocities)):
        name = ('C', 'H1', 'H2', 'H3', 'X')[i]
        residue, resname = (1, 'BRN') if i < 4 else (2, 'SLT')
        header = f'{residue:5d}{resname:<5}{name:>5}{i+1:5d}'
        lines.append(header + ''.join(f'{v:16.10f}' for v in (*list(center+offset), *velocity)))
    lines.append(' '.join(f'{v:.10f}' for v in box))
    return '\n'.join(lines)+'\n'


def mdp(timestep):
    return f'''integrator = md-vv
dt = {timestep/1000}
nsteps = 100
cutoff-scheme = Verlet
nstlist = 1
verlet-buffer-tolerance = -1
rlist = 0.8
coulombtype = Cut-off
coulomb-modifier = None
rcoulomb = 0.8
vdwtype = Cut-off
vdw-modifier = None
rvdw = 0.8
DispCorr = no
pbc = xyz
constraints = none
constraint-algorithm = lincs
lincs-order = 8
lincs-iter = 2
comm-mode = none
tcoupl = no
pcoupl = Berendsen
pcoupltype = semiisotropic
nstpcouple = 1
tau-p = 1.3
compressibility = 0.003 0.003
ref-p = 110 90
nstenergy = 10
nstcalcenergy = 1
nstlog = 10
nstxout = 10
nstvout = 10
nstfout = 10
gen-vel = no
continuation = yes
'''


def sha_bytes(value):
    return hashlib.sha256(value.encode()).hexdigest()


def rows(path, shape):
    data = np.loadtxt(path, comments=('#', '@'), ndmin=2)
    if data.shape != shape or not np.isfinite(data).all():
        raise ValueError(f'invalid {path.name} shape or nonfinite values')
    return data


def check_processed(text, timestep):
    expected_words = {'integrator': 'md-vv', 'cutoff-scheme': 'verlet',
                      'coulombtype': 'cut-off', 'coulomb-modifier': 'none',
                      'vdwtype': 'cut-off', 'vdw-modifier': 'none', 'dispcorr': 'no',
                      'pbc': 'xyz', 'constraints': 'none', 'constraint-algorithm': 'lincs',
                      'comm-mode': 'none', 'tcoupl': 'no', 'pcoupl': 'berendsen',
                      'pcoupltype': 'semiisotropic', 'gen-vel': 'no', 'continuation': 'yes'}
    expected_numbers = {'dt': [timestep/1000.], 'nsteps': [100], 'nstlist': [1],
                        'verlet-buffer-tolerance': [-1], 'rlist': [.8], 'rcoulomb': [.8],
                        'rvdw': [.8], 'lincs-order': [8], 'lincs-iter': [2], 'nstpcouple': [1],
                        'tau-p': [1.3], 'compressibility': [.003, .003], 'ref-p': [110, 90],
                        'nstenergy': [10], 'nstcalcenergy': [1], 'nstlog': [10],
                        'nstxout': [10], 'nstvout': [10], 'nstfout': [10]}
    observed = {}
    for raw in text.splitlines():
        line = raw.split(';', 1)[0]
        if '=' not in line:
            continue
        key, value = (part.strip() for part in line.split('=', 1))
        key = key.lower()
        if key in expected_words or key in expected_numbers:
            if key in observed:
                raise ValueError(f'duplicate processed setting {key}')
            observed[key] = value
    for key, expected in expected_words.items():
        if observed.get(key, '').lower() != expected:
            raise ValueError(f'processed setting {key} differs: {observed.get(key)!r}')
    for key, expected in expected_numbers.items():
        try:
            actual = [float(x) for x in observed[key].split()]
        except (KeyError, ValueError) as exc:
            raise ValueError(f'invalid processed setting {key}') from exc
        if len(actual) != len(expected) or any(not math.isfinite(x) or not math.isclose(x, y, rel_tol=1e-12, abs_tol=1e-12) for x, y in zip(actual, expected)):
            raise ValueError(f'processed setting {key} differs: {actual!r}')
    return observed


def compare(data, refs, box, timestep):
    if data.get('schema_version') != 1 or data.get('dt_fs') != timestep or len(data.get('frames', [])) != 101:
        raise ValueError('incomplete or incorrect Gumol trajectory')
    result = {'maximum': {name: 0. for name in LIMITS}, 'first_failed_step': {},
              'max_gumol_bond_error_nm': 0., 'max_reference_bond_error_nm': 0.,
              'max_constraint_virial_kj_mol': 0., 'max_scale_difference': 0., 'checkpoints': []}
    arrays = {}
    previous_box = previous_scale = None
    for step, frame in enumerate(data['frames']):
        if frame['step'] != step:
            raise ValueError('Gumol step mismatch')
        for key, shape in (('positions_nm', (5, 3)), ('velocities_nm_ps', (5, 3)),
                           ('forces_kj_mol_nm', (5, 3)), ('box_nm', (3,)),
                           ('pressure_bar', (3, 3)), ('position_virial_kj_mol', (3, 3)), ('applied_scale', (3, 3))):
            array = np.asarray(frame[key], dtype=float)
            if array.shape != shape or not np.isfinite(array).all():
                raise ValueError(f'invalid Gumol {key}')
            arrays[key] = array
        lengths = arrays['box_nm']
        scale = arrays['applied_scale']
        if np.any(lengths <= 0) or np.any(np.diag(scale) <= 0) or np.max(np.abs(scale-np.diag(np.diag(scale)))) > 1e-12:
            raise ValueError('invalid Gumol cell or scale')
        if step == 0 and np.max(np.abs(lengths-box)) > 1e-12:
            raise ValueError('Gumol initial cell differs from fixture')
        if previous_box is not None and np.max(np.abs(lengths/previous_box-np.diag(previous_scale))) > 1e-12:
            raise ValueError('recorded scale differs from cell change')
        previous_box, previous_scale = lengths.copy(), scale.copy()
        result['max_constraint_virial_kj_mol'] = max(result['max_constraint_virial_kj_mol'], float(np.max(np.abs(arrays['position_virial_kj_mol']))))
        result['max_scale_difference'] = max(result['max_scale_difference'], float(np.max(np.abs(arrays['applied_scale']-np.eye(3)))))
        if step % 10:
            continue
        ix = step//10
        for ref in refs.values():
            if abs(float(ref[ix, 0])-step*timestep/1000.) > 1e-9:
                raise ValueError('reference timestamps differ')
        refbox = refs['box'][ix, 1:4]
        if np.any(refbox <= 0) or np.max(np.abs(refs['box'][ix, 4:])) > 1e-12:
            raise ValueError('invalid reference cell')
        rq = refs['position'][ix, 1:].reshape(5, 3)
        dq = arrays['positions_nm']-rq
        dq -= refbox*np.rint(dq/refbox)
        metrics = {'position_nm': float(np.max(np.abs(dq))),
                   'velocity_nm_ps': float(np.max(np.abs(arrays['velocities_nm_ps']-refs['velocity'][ix, 1:].reshape(5, 3)))),
                   'force_kj_mol_nm': float(np.max(np.abs(arrays['forces_kj_mol_nm']-refs['force'][ix, 1:].reshape(5, 3)))),
                   'box_nm': float(np.max(np.abs(arrays['box_nm']-refbox))),
                   'pressure_bar': float(np.max(np.abs(arrays['pressure_bar']-refs['pressure'][ix, 1:].reshape(3, 3))))}
        for name, value in metrics.items():
            if not math.isfinite(value):
                raise ValueError('nonfinite comparison')
            result['maximum'][name] = max(result['maximum'][name], value)
            if value >= LIMITS[name] and name not in result['first_failed_step']:
                result['first_failed_step'][name] = step
        for label, xyz, lengths in (('gumol', arrays['positions_nm'], arrays['box_nm']), ('reference', rq, refbox)):
            err = 0.
            for i in (1, 2, 3):
                dr = xyz[i]-xyz[0]
                dr -= lengths*np.rint(dr/lengths)
                err = max(err, abs(float(np.linalg.norm(dr))-.109))
            key = f'max_{label}_bond_error_nm'
            result[key] = max(result[key], err)
        result['checkpoints'].append({'step': step, 'metrics': metrics})
    first = data['frames'][0]
    result['initial_max_force_kj_mol_nm'] = float(np.max(np.abs(first['forces_kj_mol_nm'])))
    result['initial_max_velocity_nm_ps'] = float(np.max(np.abs(first['velocities_nm_ps'])))
    result['actual_cell_change_nm'] = float(np.max(np.abs(previous_box-box)))
    result['sensitivity_passed'] = bool(result['initial_max_force_kj_mol_nm'] > 1e-3 and
        result['initial_max_velocity_nm_ps'] > 1e-3 and result['max_constraint_virial_kj_mol'] > 1e-8 and
        result['max_scale_difference'] > 1e-6 and result['actual_cell_change_nm'] > 1e-6)
    result['passed'] = bool(not result['first_failed_step'] and result['sensitivity_passed'])
    return result


def run_case(base, cell, timestep, env):
    case = {'cell_index': cell, 'timestep_fs': timestep, 'failure': None}
    try:
        case_dir = base/f'cell{cell}-{int(timestep)}fs'
        case_dir.mkdir()
        gro, settings = fixture(cell), mdp(timestep)
        for name, value in (('system.gro', gro), ('system.top', TOPOLOGY), ('settings.mdp', settings),
                            ('residuetypes.dat', RESIDUE_TYPES)):
            (case_dir/name).write_text(value)
        case['fixture_sha256'] = sha_bytes(gro)
        case['topology_sha256'] = sha_bytes(TOPOLOGY)
        case['settings_sha256'] = sha_bytes(settings)
        case['fixture_gro'] = gro
        commands = []
        def run(command, data=None):
            command = list(map(str, command))
            proc = subprocess.run(command, cwd=case_dir, env=env, input=data, text=True,
                                  capture_output=True, timeout=120, errors='replace')
            commands.append(command)
            if proc.returncode:
                raise RuntimeError(f'{command}: exit {proc.returncode}: {proc.stderr[-3500:]}')
            return proc
        gumol = json.loads(run([BINARY, 'system.gro', str(timestep)]).stdout)
        pre = run([GMX, 'grompp', '-f', 'settings.mdp', '-c', 'system.gro', '-p', 'system.top',
                   '-o', 'run.tpr', '-po', 'processed.mdp', '-maxwarn', '2'])
        case['grompp_warnings'] = re.findall(r'WARNING \d+ \[.*?(?=\n\s*\n)', pre.stderr, re.S)
        if len(case['grompp_warnings']) != 2 or 'Berendsen barostat does not generate' not in pre.stderr or 'not using center of mass motion removal' not in pre.stderr:
            raise ValueError(f'unexpected preprocessing warnings: {pre.stderr[-3500:]}')
        processed = (case_dir/'processed.mdp').read_text()
        case['processed_mdp_sha256'] = sha_bytes(processed)
        case['processed_mdp'] = processed
        case['processed_settings_verified'] = check_processed(processed, timestep)
        run([GMX, 'mdrun', '-s', 'run.tpr', '-deffnm', 'run', '-nt', '1', '-nb', 'cpu'])
        log = (case_dir/'run.log').read_text()
        if 'Using the modular simulator.' not in log or not re.search(r'(?im)^\s*lincs\s+\d', log):
            raise ValueError('reference did not report LINCS and modular simulator')
        run([GMX, 'traj', '-s', 'run.tpr', '-f', 'run.trr', '-ox', 'pos.xvg', '-ov', 'vel.xvg',
             '-of', 'force.xvg', '-ob', 'box.xvg', '-xvg', 'none', '-fp'], '0\n')
        names = [f'Pres-{i}{j}' for i in 'XYZ' for j in 'XYZ']
        run([GMX, 'energy', '-f', 'run.edr', '-o', 'pressure.xvg', '-xvg', 'xmgrace', '-dp'], '\n'.join(names)+'\n0\n')
        text = (case_dir/'pressure.xvg').read_text()
        legends = re.findall(r'^\s*@\s+s(\d+)\s+legend\s+"([^"]+)"\s*$', text, re.MULTILINE)
        if legends != [(str(i), name) for i, name in enumerate(names)] or '@    yaxis  label "(bar)"' not in text:
            raise ValueError('pressure labels or units differ')
        refs = {name: rows(case_dir/file, shape) for name, file, shape in
                [('position', 'pos.xvg', (11, 16)), ('velocity', 'vel.xvg', (11, 16)),
                 ('force', 'force.xvg', (11, 16)), ('box', 'box.xvg', (11, 7)), ('pressure', 'pressure.xvg', (11, 10))]}
        case['comparison'] = compare(gumol, refs, prior.CELLS[cell], timestep)
        case['commands'] = commands
        case['passed'] = case['comparison']['passed']
    except Exception as exc:
        case['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
        case['passed'] = False
    return case


def main():
    if REPORT.exists():
        raise FileExistsError(f'refusing to overwrite {REPORT}')
    first = json.loads(FIRST_REPORT.read_text())
    if first['status'] != 'failed' or not all('residuetypes.dat' in c['failure']['message'] for c in first['cases']):
        raise ValueError('first report does not record the expected runtime failure')
    if json.loads(PRIOR_REPORT.read_text())['status'] != 'passed':
        raise ValueError('expected completed runtime comparison')
    files = [PROTOCOL, FOLLOWUP, SETTINGS_PROTOCOL, FIRST_REPORT, PRIOR_REPORT, Path(__file__).resolve(), Path(prior.__file__).resolve(), Path(coupled.__file__).resolve(),
             EXAMPLE, BINARY, GMX, LIBRARY, ROOT/'Cargo.lock']
    for crate in ('gumol-core', 'gumol-sim', 'gumol-input'):
        files += sorted((ROOT/crate/'src').rglob('*.rs'))
    pins = {str(p): coupled.sha(p) for p in files}
    with tempfile.TemporaryDirectory(prefix='gumol-branch-gmx-') as name:
        base = Path(name)
        (base/'libgromacs_d.so.9').symlink_to(LIBRARY)
        env = {k: v for k, v in os.environ.items() if not k.startswith('LD_')}
        env.update(LD_LIBRARY_PATH=str(base), OMP_NUM_THREADS='1', RAYON_NUM_THREADS='1')
        version = subprocess.check_output([str(GMX), '--version'], env=env, text=True, stderr=subprocess.STDOUT)
        if 'Precision:           double' not in version or 'GROMACS version:     2024.5' not in version:
            raise ValueError('unexpected reference version')
        report = {'schema_version': 1, 'kind': 'hydrogen-branch-gmx-pressure', 'status': 'incomplete',
                  'input_sha256': pins, 'gromacs_version': version, 'numpy_version': np.__version__,
                  'topology': TOPOLOGY, 'residue_types': RESIDUE_TYPES,
                  'residue_types_sha256': sha_bytes(RESIDUE_TYPES), 'limits': LIMITS, 'cases': [], 'failure': None,
                  'limitations': 'Short synthetic pressure comparison; no thermostat, real membrane, full force field, GPU or production ensemble.'}
        try:
            for cell in (0, 1):
                for timestep in (1., 2.):
                    case = run_case(base, cell, timestep, env)
                    report['cases'].append(case)
                    print(json.dumps({'cell': cell, 'timestep_fs': timestep, 'passed': case['passed'],
                                      'failure': case['failure']}), flush=True)
            if any(coupled.sha(Path(path)) != digest for path, digest in pins.items()):
                raise ValueError('input or executable changed during calculation')
            report['status'] = 'passed' if len(report['cases']) == 4 and all(c['passed'] for c in report['cases']) else 'failed'
        except Exception as exc:
            report['status'] = 'failed'
            report['failure'] = {'type': type(exc).__name__, 'message': str(exc)}
    with REPORT.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    if report['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
